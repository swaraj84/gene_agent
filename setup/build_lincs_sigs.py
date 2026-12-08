"""
Build the LINCS KO signature summary parquet.

For each gene in SEED_GENES, fetches the L1000 CRISPR Knockout (or shRNA)
consensus signature from SigCom LINCS and stores the top 50 up/down genes.

Run from gene_agent/:
    python setup/build_lincs_sigs.py

Outputs:
    data/lincs_ko_sigs.parquet   (~20 KB, zstd compressed)

Schema:
    target_gene  Utf8     — gene whose KO was measured
    direction    Utf8     — "up" | "down"
    gene         Utf8     — responding gene
    score        Float32  — mean rank score from L1000
    rank         Int32    — 1-based rank within direction
    pert_type    Utf8     — signature actually used: "CRISPR Knockout" or "shRNA"

Re-running the script skips genes already present in the parquet unless
--force is passed.
"""
import os, sys, json, gzip, io, time
import requests

SCRIPT_DIR  = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(SCRIPT_DIR, ".."))

DATA_DIR    = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "data"))
PARQUET     = os.path.join(DATA_DIR, "lincs_ko_sigs.parquet")
SIGCOM_META = "https://maayanlab.cloud/sigcom-lincs/metadata-api"
TOP_N       = 50          # genes stored per direction per target

os.makedirs(DATA_DIR, exist_ok=True)

from graph.schema import SEED_GENES

try:
    import polars as pl
except ImportError:
    sys.exit("ERROR: polars not installed. Activate the gene_agent conda environment.")


# ── helpers ────────────────────────────────────────────────────────────────────

def _fetch_sig_metadata(gene: str) -> tuple[str, str] | None:
    """Return (s3_url, pert_type) for the best available KO signature."""
    for pert_type in ("CRISPR Knockout", "shRNA"):
        try:
            resp = requests.get(
                f"{SIGCOM_META}/signatures",
                params={"filter": json.dumps({
                    "where": {
                        "meta.cmap_name": gene,
                        "meta.pert_type": pert_type,
                    }
                })},
                timeout=40,
            )
            resp.raise_for_status()
            sigs = resp.json()
            if sigs:
                url = sigs[0]["meta"].get("persistent_id", "")
                pt  = sigs[0]["meta"].get("pert_type", pert_type)
                if url:
                    return url, pt
        except Exception as e:
            print(f"    metadata ({pert_type}) failed: {e}")
    return None


def _parse_sig_tsv(content: bytes) -> list[tuple[str, float]]:
    """Parse a .tsv.gz signature file; return [(gene, score)] sorted desc."""
    with gzip.open(io.BytesIO(content)) as fh:
        lines = fh.read().decode().split("\n")
    rows = []
    for line in lines[1:]:
        parts = line.strip().split("\t")
        if len(parts) >= 2:
            try:
                rows.append((parts[0], float(parts[1])))
            except ValueError:
                pass
    rows.sort(key=lambda x: x[1], reverse=True)
    return rows


def fetch_gene(gene: str) -> list[dict] | None:
    """Download and parse; return list of row dicts, or None on failure."""
    meta = _fetch_sig_metadata(gene)
    if not meta:
        return None
    s3_url, pert_type = meta

    try:
        r = requests.get(s3_url, timeout=60)
        r.raise_for_status()
    except Exception as e:
        print(f"    S3 download failed: {e}")
        return None

    rows = _parse_sig_tsv(r.content)
    if not rows:
        return None

    records = []
    for rank, (g, s) in enumerate(rows[:TOP_N], start=1):
        records.append({"target_gene": gene, "direction": "up",
                        "gene": g, "score": float(s), "rank": rank,
                        "pert_type": pert_type})
    for rank, (g, s) in enumerate(reversed(rows[-TOP_N:]), start=1):
        records.append({"target_gene": gene, "direction": "down",
                        "gene": g, "score": float(s), "rank": rank,
                        "pert_type": pert_type})
    return records


# ── main ───────────────────────────────────────────────────────────────────────

force = "--force" in sys.argv

# Load already-completed genes from an existing parquet
done: set[str] = set()
if os.path.exists(PARQUET) and not force:
    existing = pl.read_parquet(PARQUET)
    done = set(existing["target_gene"].unique().to_list())
    print(f"Existing parquet: {len(done)} genes already present (use --force to rebuild all)")

genes_todo = [g for g in SEED_GENES if g not in done]
if not genes_todo:
    print("All seed genes already in parquet. Done.")
    sys.exit(0)

print(f"\nFetching LINCS KO signatures for {len(genes_todo)} gene(s) …\n")

all_records: list[dict] = []
for i, gene in enumerate(genes_todo):
    print(f"  [{i+1}/{len(genes_todo)}] {gene:<10}", end=" ", flush=True)
    result = fetch_gene(gene)
    if result:
        all_records.extend(result)
        print(f"OK  ({len(result)} rows, {result[0]['pert_type']})")
    else:
        print("not found — skipped")
    time.sleep(0.3)   # polite to the API

if not all_records:
    print("\nNo new signatures fetched.")
    sys.exit(0)

new_df = pl.DataFrame(all_records, schema={
    "target_gene": pl.Utf8,
    "direction":   pl.Utf8,
    "gene":        pl.Utf8,
    "score":       pl.Float32,
    "rank":        pl.Int32,
    "pert_type":   pl.Utf8,
})

# Merge with existing if incremental run
if os.path.exists(PARQUET) and not force:
    # how="diagonal" tolerates an older parquet without the pert_type column
    combined = pl.concat([pl.read_parquet(PARQUET), new_df], how="diagonal").sort("target_gene")
else:
    combined = new_df.sort("target_gene")

combined.write_parquet(PARQUET, compression="zstd")

print(f"\n→ {PARQUET}")
print(f"  {len(combined):,} rows  |  {combined['target_gene'].n_unique()} gene(s)  |  {TOP_N} per direction")
print("\nRun the dashboard — perturbation.py will now use the parquet (< 5 ms per query).")
