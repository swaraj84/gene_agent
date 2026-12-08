"""
Pathway perturbation — three independent tiers:
  Tier 1 (local)  : Reactome membership inference via DuckDB parquet
  Tier 2 (API)    : OmniPath causal signaling chains
  Tier 3 (API)    : SigCom LINCS L1000 consensus KO/knockdown signature (no key)
Each tier is independent — failure in tier 3 never blocks tier 1/2 results.
"""
import json
import os
import requests
import duckdb
import sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import config

OMNIPATH_URL   = "https://omnipathdb.org/interactions"
SIGCOM_META    = "https://maayanlab.cloud/sigcom-lincs/metadata-api"


# ── Tier 1: Reactome membership inference ─────────────────────────────────────

def _tier1_reactome(entrez_id: str) -> list[dict]:
    parquet = config.PARQUET["reactome"]
    if not os.path.exists(parquet):
        return []
    try:
        con = duckdb.connect()
        df = con.execute(
            f"SELECT DISTINCT reactome_id, pathway_name FROM '{parquet}' WHERE entrez_id = ?",
            [entrez_id],
        ).df()
        return [
            {
                "tier":       1,
                "pathway":    row["pathway_name"],
                "reactome_id": row["reactome_id"],
                "effect":     "membership",
                "drug":       None,
            }
            for _, row in df.iterrows()
        ]
    except Exception as e:
        print(f"[perturbation] Tier 1 Reactome failed: {e}")
        return []


# ── Tier 2: OmniPath causal chains ────────────────────────────────────────────

def _tier2_omnipath(gene_symbol: str) -> list[dict]:
    """
    Fetches causal edges from OmniPath in both directions:
      - sources=gene  → downstream: what this gene signals to
      - targets=gene  → upstream: what regulates this gene
    Returns activation/inhibition calls on direct neighbours.
    """
    base_params = {
        "datasets":    "omnipath",
        "genesymbols": 1,
        "format":      "json",
    }
    raw: list[dict] = []
    for direction_param in ({"sources": gene_symbol}, {"targets": gene_symbol}):
        try:
            resp = requests.get(
                OMNIPATH_URL,
                params={**base_params, **direction_param},
                timeout=20,
            )
            resp.raise_for_status()
            raw.extend(resp.json())
        except Exception as e:
            print(f"[perturbation] Tier 2 OmniPath ({list(direction_param)[0]}) failed: {e}")

    seen_pairs: set = set()
    rows = []
    for edge in raw:
        src = edge.get("source_genesymbol") or edge.get("source", "")
        tgt = edge.get("target_genesymbol") or edge.get("target", "")
        pair = (src, tgt)
        if pair in seen_pairs or len(rows) >= 40:
            continue
        seen_pairs.add(pair)
        if edge.get("is_inhibition"):
            effect = "inhibition"
        elif edge.get("is_stimulation"):
            effect = "activation"
        else:
            effect = "unknown"
        rows.append({
            "tier":    2,
            "source":  src,
            "target":  tgt,
            "effect":  effect,
            "drug":    None,
            "pathway": None,
        })
    return rows


# ── Tier 3: SigCom LINCS L1000 consensus signature ────────────────────────────

def _tier3_sigcom_lincs(gene_symbol: str) -> list[dict]:
    """
    Returns the L1000 CRISPR Knockout (or shRNA) consensus signature for the
    gene as top 15 up/down regulated genes on knockdown.

    Fast path  — parquet lookup (< 5 ms) if build_lincs_sigs.py has been run.
    Slow path  — live SigCom LINCS API + S3 download (~40 s, no key needed).
                 Result is not persisted; re-cached each session via st.cache_data.
    """
    # ── Fast path: pre-built parquet ──────────────────────────────────────────
    parquet = config.PARQUET.get("lincs_sigs", "")
    if parquet and os.path.exists(parquet):
        try:
            import polars as pl
            df = (pl.scan_parquet(parquet)
                    .filter(pl.col("target_gene") == gene_symbol)
                    .sort("rank")
                    .collect())
            if not df.is_empty():
                up   = df.filter(pl.col("direction") == "up").head(15)
                down = df.filter(pl.col("direction") == "down").head(15)
                # Parquets built before pert_type was stored can't tell CRISPR
                # from shRNA — say so rather than guess.
                pert = (df["pert_type"][0] if "pert_type" in df.columns and df["pert_type"][0]
                        else "Knockout/knockdown (type not stored)")
                # Return scores too, so cached and live paths plot the same quantity.
                return [{
                    "tier":            3,
                    "pert_type":       pert,
                    "effect":          "knockdown",
                    "top_up":          up["gene"].to_list(),
                    "top_down":        down["gene"].to_list(),
                    "top_up_scores":   [round(float(s), 3) for s in up["score"].to_list()],
                    "top_down_scores": [round(float(s), 3) for s in down["score"].to_list()],
                    "drug":            None,
                    "pathway":         None,
                }]
        except Exception as e:
            print(f"[perturbation] LINCS parquet lookup failed: {e}")

    # ── Slow path: live API ───────────────────────────────────────────────────
    import gzip, io as _io
    print(f"[perturbation] Tier 3 live API fetch for {gene_symbol} (parquet not built yet)")

    sigs, found_pert_type, s3_url = [], "CRISPR Knockout", ""
    for pert_type in ("CRISPR Knockout", "shRNA"):
        try:
            resp = requests.get(
                f"{SIGCOM_META}/signatures",
                params={"filter": json.dumps({
                    "where": {"meta.cmap_name": gene_symbol, "meta.pert_type": pert_type}
                })},
                timeout=40,
            )
            resp.raise_for_status()
            sigs = resp.json()
            if sigs:
                s3_url         = sigs[0]["meta"].get("persistent_id", "")
                found_pert_type = sigs[0]["meta"].get("pert_type", pert_type)
                break
        except Exception as e:
            print(f"[perturbation] SigCom LINCS metadata ({pert_type}) failed: {e}")

    if not sigs or not s3_url:
        return []

    try:
        r = requests.get(s3_url, timeout=60)
        r.raise_for_status()
        with gzip.open(_io.BytesIO(r.content)) as fh:
            lines = fh.read().decode().split("\n")
    except Exception as e:
        print(f"[perturbation] SigCom LINCS S3 download failed: {e}")
        return []

    rows = []
    for line in lines[1:]:
        parts = line.strip().split("\t")
        if len(parts) >= 2:
            try:
                rows.append((parts[0], float(parts[1])))
            except ValueError:
                pass

    if not rows:
        return []

    rows.sort(key=lambda x: x[1], reverse=True)
    top_up_rows   = rows[:15]
    top_down_rows = rows[-15:][::-1]   # most negative first
    return [{
        "tier":            3,
        "pert_type":       found_pert_type,
        "effect":          "knockdown",
        "top_up":          [g for g, _ in top_up_rows],
        "top_down":        [g for g, _ in top_down_rows],
        "top_up_scores":   [round(s, 3) for _, s in top_up_rows],
        "top_down_scores": [round(s, 3) for _, s in top_down_rows],
        "drug":            None,
        "pathway":         None,
    }]


# ── Tier 3b: Enrichr pathway enrichment on LINCS gene lists ──────────────────

# Sex-chromosome genes that top LINCS consensus signatures because of the sex
# mix of the pooled cell lines, not the knockout (e.g. RPS4Y1 is EGFR's #1
# down gene). Flagged in the UI and kept out of the Enrichr input.
SEX_LINKED_GENES = frozenset({
    "XIST", "TSIX", "RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY",
})

_ENRICHR_URL = "https://maayanlab.cloud/Enrichr"
_ENRICHR_LIBS = ["Reactome_2022", "MSigDB_Hallmark_2020", "KEGG_2021_Human"]


def enrich_lincs_signature(up_genes: list[str], down_genes: list[str]) -> dict:
    """
    Submits LINCS up/down gene lists to Enrichr and returns, per direction, the
    top 8 terms across Reactome 2022, MSigDB Hallmark 2020 and KEGG 2021 Human,
    ranked by adjusted p-value. No significance cutoff is applied.
    SEX_LINKED_GENES are removed from both lists before submission.

    No package dependency — direct REST calls to the Enrichr API (free, no key).
    Returns {"up": [{term, padj, gene_set}, ...], "down": [...]} or empty lists on failure.
    """
    results: dict[str, list] = {"up": [], "down": []}

    up_genes   = [g for g in up_genes   if g not in SEX_LINKED_GENES]
    down_genes = [g for g in down_genes if g not in SEX_LINKED_GENES]
    for direction, genes in [("up", up_genes[:50]), ("down", down_genes[:50])]:
        if not genes:
            continue
        try:
            # Step 1: submit list — Enrichr requires multipart/form-data, not urlencoded
            resp = requests.post(
                f"{_ENRICHR_URL}/addList",
                files={"list": (None, "\n".join(genes)), "description": (None, f"LINCS_{direction}")},
                timeout=15,
            )
            resp.raise_for_status()
            user_list_id = resp.json().get("userListId")
            if not user_list_id:
                continue

            # Step 2: fetch enrichment results for each library
            # Collect all results and return top 8 by padj (no cutoff —
            # small gene lists often miss FDR 5% even with real biology).
            top: list[dict] = []
            for lib in _ENRICHR_LIBS:
                r = requests.get(
                    f"{_ENRICHR_URL}/enrich",
                    params={"userListId": user_list_id, "backgroundType": lib},
                    timeout=15,
                )
                r.raise_for_status()
                lib_results = r.json().get(lib, [])
                for row in lib_results:
                    # Enrichr row: [rank, term, p, z, combined, genes, adj_p, ...]
                    if len(row) >= 7:
                        try:
                            padj = float(row[6])
                        except (ValueError, TypeError):
                            continue
                        genes = row[5] if isinstance(row[5], list) else []
                        top.append({
                            "term":      row[1],
                            "padj":      round(padj, 4),
                            "pval":      round(float(row[2]), 4),
                            "n_genes":   len(genes),
                            "genes":     genes[:20],
                            "gene_set":  lib.replace("_2022", "").replace("_2021_Human", "")
                                            .replace("_2020", ""),
                        })
            top.sort(key=lambda x: x["padj"])
            results[direction] = top[:8]
        except Exception as e:
            print(f"[perturbation] Enrichr {direction} failed: {e}")

    return results


# ── Public interface ───────────────────────────────────────────────────────────

def fetch(gene_symbol: str, entrez_id: str = "") -> list[dict]:
    """
    Returns perturbation rows from all three tiers combined.
    Rows are tagged with tier (1 | 2 | 3) so the UI can filter/group them.
    """
    results: list[dict] = []
    results.extend(_tier1_reactome(entrez_id))
    results.extend(_tier2_omnipath(gene_symbol))
    results.extend(_tier3_sigcom_lincs(gene_symbol))
    return results
