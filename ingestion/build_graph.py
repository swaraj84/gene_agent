"""
One-time ingestion: build nodes.parquet + edges.parquet from all local sources + APIs.

Run from gene_agent/:
    python ingestion/build_graph.py

Outputs:
    data/nodes.parquet   — ~65k nodes (genes, drugs, pathways, diseases, tissues, cell types)
    data/edges.parquet   — ~1-2M edges
    (graph/loader.get_connection builds DuckDB views over both parquets in memory;
     no gene_agent.db is written)

Canonical IDs:
    gene     → uppercase gene symbol  (e.g. "EGFR")
    drug     → lowercase drug name    (e.g. "erlotinib")
    pathway  → Reactome ID            (e.g. "R-HSA-177929")
    disease  → EFO/MONDO ID           (e.g. "EFO_0000616")
    tissue   → lowercase tissue name
    cell_type→ lowercase cell type name
"""
import os, sys, json, time, math, requests
import duckdb
import polars as pl
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from graph.schema import (
    NODE_GENE, NODE_DRUG, NODE_PATHWAY, NODE_DISEASE, NODE_TISSUE, NODE_CELL_TYPE,
    EDGE_ASSOCIATED_WITH, EDGE_TARGETS, EDGE_INHIBITS, EDGE_ACTIVATES,
    EDGE_MODULATES, EDGE_PARTICIPATES_IN, EDGE_INTERACTS_WITH, EDGE_EXPRESSED_IN,
    EDGE_INDICATED_FOR, EDGE_IMPLICATED_IN,
    DB_OPEN_TARGETS, DB_REACTOME, DB_DGIDB, DB_OMNIPATH, DB_HPA_IHC, DB_HPA_MS, DB_GTEX,
    SEED_GENES,
)

DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))

NODES_PQ = os.path.join(DATA_DIR, "nodes.parquet")
EDGES_PQ = os.path.join(DATA_DIR, "edges.parquet")

_EDGE_COLS = [
    "source_id", "source_type", "edge_type",
    "target_id", "target_type",
    "evidence_score", "source_db", "metadata_json",
]
_NODE_COLS = ["node_id", "node_type", "name", "synonyms"]

# ── Helpers ───────────────────────────────────────────────────────────────────

def _edge(src_id, src_type, etype, tgt_id, tgt_type, score, db, meta=None):
    return {
        "source_id":      str(src_id),
        "source_type":    src_type,
        "edge_type":      etype,
        "target_id":      str(tgt_id),
        "target_type":    tgt_type,
        "evidence_score": float(score),
        "source_db":      db,
        "metadata_json":  json.dumps(meta or {}),
    }

def _node(node_id, ntype, name, synonyms=""):
    return {"node_id": str(node_id), "node_type": ntype, "name": str(name), "synonyms": str(synonyms)}


def _minmax_series(vals: list[float]) -> list[float]:
    mn, mx = min(vals), max(vals)
    rng = mx - mn
    if rng == 0:
        return [1.0] * len(vals)
    return [(v - mn) / rng for v in vals]


# ── Source 1: Reactome ────────────────────────────────────────────────────────

def _mygene_entrez_to_symbol(entrez_ids: list[str]) -> dict[str, str]:
    """Batch-query MyGene.info to map Entrez IDs → gene symbols. Returns {entrez_id: symbol}."""
    mapping = {}
    clean = [e for e in entrez_ids if e.isdigit()]
    print(f"  Querying MyGene.info for {len(clean):,} Entrez IDs ({math.ceil(len(clean)/1000)} batches) ...")
    for i in range(0, len(clean), 1000):
        batch = clean[i : i + 1000]
        try:
            resp = requests.post(
                "https://mygene.info/v3/gene",
                data={"ids": ",".join(batch), "fields": "symbol", "species": "9606"},
                headers={"Content-Type": "application/x-www-form-urlencoded"},
                timeout=30,
            )
            resp.raise_for_status()
            for hit in resp.json():
                if isinstance(hit, dict) and "symbol" in hit:
                    mapping[hit.get("query", hit.get("_id", ""))] = hit["symbol"].upper()
        except Exception as e:
            print(f"  [WARN] MyGene batch {i//1000+1} failed: {e}")
    print(f"  Mapped {len(mapping):,} Entrez IDs")
    return mapping


def ingest_reactome() -> tuple[list[dict], list[dict]]:
    """gene (symbol) → pathway (Reactome ID) edges at evidence_score=1.0."""
    path = os.path.join(DATA_DIR, "reactome.parquet")
    if not os.path.exists(path):
        print("  SKIP: reactome.parquet not found")
        return [], []

    con = duckdb.connect()
    df = con.execute(
        f"SELECT DISTINCT entrez_id, reactome_id, pathway_name FROM '{path}'"
    ).df()

    entrez_ids = df["entrez_id"].unique().tolist()
    symbol_map = _mygene_entrez_to_symbol(entrez_ids)

    edges, nodes = [], []
    pathway_seen = set()
    for _, row in df.iterrows():
        sym = symbol_map.get(str(row["entrez_id"]))
        if not sym:
            continue
        pid = row["reactome_id"]
        pname = row["pathway_name"]
        edges.append(_edge(sym, NODE_GENE, EDGE_PARTICIPATES_IN, pid, NODE_PATHWAY, 1.0, DB_REACTOME))
        if pid not in pathway_seen:
            nodes.append(_node(pid, NODE_PATHWAY, pname))
            pathway_seen.add(pid)

    print(f"  Reactome: {len(edges):,} edges, {len(pathway_seen):,} pathway nodes")
    return edges, nodes


# ── Source 2: DGIdb ───────────────────────────────────────────────────────────

_DGIDB_ETYPE = {
    "inhibitor":          EDGE_INHIBITS,
    "antagonist":         EDGE_INHIBITS,
    "blocker":            EDGE_INHIBITS,
    "suppressor":         EDGE_INHIBITS,
    "agonist":            EDGE_ACTIVATES,
    "activator":          EDGE_ACTIVATES,
    "inducer":            EDGE_ACTIVATES,
    "stimulator":         EDGE_ACTIVATES,
}

def ingest_dgidb() -> tuple[list[dict], list[dict]]:
    """drug → gene edges from DGIdb."""
    path = os.path.join(DATA_DIR, "dgidb.parquet")
    if not os.path.exists(path):
        print("  SKIP: dgidb.parquet not found")
        return [], []

    con = duckdb.connect()
    df = con.execute(
        f"""SELECT gene_name, drug_name, interaction_type, approved, anti_neoplastic
            FROM '{path}'
            WHERE gene_name IS NOT NULL AND drug_name IS NOT NULL
              -- the DGIdb TSV writes unmapped genes/drugs (e.g. bacterial
              -- targets of rifampin) as the literal string 'NULL'
              AND upper(gene_name) <> 'NULL' AND upper(drug_name) <> 'NULL'"""
    ).df()

    edges, nodes = [], []
    drug_seen = set()
    for _, row in df.iterrows():
        gene  = str(row["gene_name"]).upper().strip()
        drug  = str(row["drug_name"]).lower().strip()
        itype = str(row["interaction_type"] or "").lower()
        approved = str(row["approved"] or "").upper() == "TRUE"

        etype = _DGIDB_ETYPE.get(itype, EDGE_MODULATES)
        score = 0.8 if approved else 0.5

        edges.append(_edge(drug, NODE_DRUG, etype, gene, NODE_GENE, score, DB_DGIDB,
                           {"interaction_type": itype, "approved": approved,
                            "anti_neoplastic": str(row["anti_neoplastic"] or "").upper() == "TRUE"}))
        if drug not in drug_seen:
            nodes.append(_node(drug, NODE_DRUG, row["drug_name"]))
            drug_seen.add(drug)

    print(f"  DGIdb: {len(edges):,} edges, {len(drug_seen):,} drug nodes")
    return edges, nodes


# ── Source 3: HPA IHC ─────────────────────────────────────────────────────────

_HPA_LEVEL_SCORE = {"High": 1.0, "Medium": 0.75, "Low": 0.5}

def ingest_hpa_ihc() -> tuple[list[dict], list[dict]]:
    """gene → tissue expressed_in edges from HPA IHC data."""
    path = os.path.join(DATA_DIR, "hpa_tissue.parquet")
    if not os.path.exists(path):
        print("  SKIP: hpa_tissue.parquet not found")
        return [], []

    df = (
        pl.scan_parquet(path)
        .filter(pl.col("Level") != "Not detected")
        .select(["Gene name", "Tissue", "Level"])
        .unique()
        .collect()
    )

    edges, nodes = [], []
    tissue_seen, gene_seen = set(), set()

    for row in df.to_dicts():
        gene   = str(row["Gene name"]).upper().strip()
        tissue = str(row["Tissue"]).lower().strip()
        score  = _HPA_LEVEL_SCORE.get(row["Level"], 0.5)

        edges.append(_edge(gene, NODE_GENE, EDGE_EXPRESSED_IN, tissue, NODE_TISSUE, score,
                           DB_HPA_IHC, {"protein_level": row["Level"]}))
        if gene not in gene_seen:
            nodes.append(_node(gene, NODE_GENE, row["Gene name"]))
            gene_seen.add(gene)
        if tissue not in tissue_seen:
            nodes.append(_node(tissue, NODE_TISSUE, row["Tissue"]))
            tissue_seen.add(tissue)

    print(f"  HPA IHC: {len(edges):,} edges, {len(tissue_seen)} tissues, {len(gene_seen):,} genes")
    return edges, nodes


# ── Source 4: HPA MS ──────────────────────────────────────────────────────────

def ingest_hpa_ms() -> tuple[list[dict], list[dict]]:
    """gene → tissue expressed_in edges from HPA mass spectrometry data (top 10 tissues per gene)."""
    path = os.path.join(DATA_DIR, "hpa_ms.parquet")
    if not os.path.exists(path):
        print("  SKIP: hpa_ms.parquet not found")
        return [], []

    # Aggregate: mean intensity per gene × tissue
    df = (
        pl.scan_parquet(path)
        .filter(pl.col("Intensity").is_not_null())
        .group_by(["Gene name", "Tissue"])
        .agg(pl.col("Intensity").mean().alias("mean_intensity"))
        .collect()
    )

    edges, nodes = [], []
    tissue_seen = set()

    # Min-max normalize per gene, keep top 10 tissues
    for gene_name, grp in df.group_by("Gene name"):
        gene = str(gene_name).upper().strip()
        vals = grp["mean_intensity"].to_list()
        tissues = grp["Tissue"].to_list()
        normed = _minmax_series(vals)

        # Sort by normed score, keep top 10
        pairs = sorted(zip(normed, tissues), reverse=True)[:10]
        for score, tissue in pairs:
            if score < 0.1:
                continue
            t_key = tissue.lower().strip()
            edges.append(_edge(gene, NODE_GENE, EDGE_EXPRESSED_IN, t_key, NODE_TISSUE, round(score, 4),
                               DB_HPA_MS, {"ms_intensity_norm": round(score, 4)}))
            if t_key not in tissue_seen:
                nodes.append(_node(t_key, NODE_TISSUE, tissue))
                tissue_seen.add(t_key)

    print(f"  HPA MS: {len(edges):,} edges")
    return edges, nodes


# ── Source 5: GTEx bulk ───────────────────────────────────────────────────────

def ingest_gtex() -> tuple[list[dict], list[dict]]:
    """gene → tissue expressed_in edges from GTEx bulk RNA-seq (top 10 tissues per gene)."""
    path = os.path.join(DATA_DIR, "gtex_median.parquet")
    if not os.path.exists(path):
        print("  SKIP: gtex_median.parquet not found")
        return [], []

    con = duckdb.connect()
    cols = con.execute(f"DESCRIBE SELECT * FROM '{path}' LIMIT 1").df()["column_name"].tolist()
    tissue_cols = [c for c in cols if c not in ("Name", "Description")]

    # Read all rows but only select gene symbol and tissue columns
    # Quote all column names — some have hyphens (e.g. Brain_Spinal_cord_cervical_c-1)
    quoted_cols = ", ".join(f'"{c}"' for c in tissue_cols)
    df = con.execute(f'SELECT Description, {quoted_cols} FROM \'{path}\'').df()

    edges, nodes = [], []
    tissue_seen = set()

    for _, row in df.iterrows():
        gene = str(row["Description"]).upper().strip()
        tpm_vals = [float(row[tc]) if row[tc] is not None else 0.0 for tc in tissue_cols]

        # Skip if gene is entirely silent
        if max(tpm_vals) == 0:
            continue

        normed = _minmax_series(tpm_vals)
        pairs = sorted(zip(normed, tissue_cols), reverse=True)[:10]

        for score, tc in pairs:
            if score < 0.1:
                continue
            tissue_name = tc.replace("_", " ").lower().strip()
            edges.append(_edge(gene, NODE_GENE, EDGE_EXPRESSED_IN, tissue_name, NODE_TISSUE,
                               round(score, 4), DB_GTEX, {"tpm_norm": round(score, 4)}))
            if tissue_name not in tissue_seen:
                nodes.append(_node(tissue_name, NODE_TISSUE, tc.replace("_", " ")))
                tissue_seen.add(tissue_name)

    print(f"  GTEx: {len(edges):,} edges, {len(tissue_seen)} tissues")
    return edges, nodes


# ── Source 6: Open Targets API ────────────────────────────────────────────────

_OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

_OT_QUERY = """
query TargetDossier($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    associatedDiseases(page: {index: 0, size: 50}) {
      rows {
        disease { id name }
        score
      }
    }
    drugAndClinicalCandidates {
      rows {
        drug { id name mechanismsOfAction { rows { mechanismOfAction } } }
        maxClinicalStage
        diseases { disease { name } }
      }
    }
    pathways {
      pathwayId
      pathway
    }
  }
}
"""

# Single source of truth shared with build_ot_bulk.py and graph/chains.py.
from graph.schema import PHASE_SCORE as _PHASE_SCORE


def ingest_open_targets(symbols: list[str]) -> tuple[list[dict], list[dict]]:
    """
    Fetch disease + drug + pathway edges from Open Targets for a list of gene symbols.
    Requires harmonizer to convert symbol → Ensembl ID first.
    """
    import sys; sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
    try:
        from agents.harmonizer import run as harmonize
    except Exception:
        print("  SKIP Open Targets: harmonizer not importable")
        return [], []

    edges, nodes = [], []
    disease_seen, drug_seen, pathway_seen, gene_seen = set(), set(), set(), set()

    for symbol in symbols:
        try:
            ids = harmonize(symbol)
        except Exception:
            continue
        ensembl_id = ids.get("ensembl_id", "")
        if not ensembl_id:
            continue
        gene = symbol.upper()

        try:
            resp = requests.post(_OT_URL,
                                 json={"query": _OT_QUERY, "variables": {"ensemblId": ensembl_id}},
                                 timeout=15)
            resp.raise_for_status()
            data = resp.json().get("data", {}).get("target") or {}
        except Exception as e:
            print(f"  [WARN] Open Targets {symbol}: {e}")
            continue

        if gene not in gene_seen:
            nodes.append(_node(gene, NODE_GENE, symbol))
            gene_seen.add(gene)

        # Disease edges
        for row in (data.get("associatedDiseases") or {}).get("rows", []):
            dis = row.get("disease", {})
            did   = dis.get("id", "")
            dname = dis.get("name", "")
            score = float(row.get("score", 0.5))
            if not did:
                continue
            edges.append(_edge(gene, NODE_GENE, EDGE_ASSOCIATED_WITH, did, NODE_DISEASE, score,
                               DB_OPEN_TARGETS))
            if did not in disease_seen:
                nodes.append(_node(did, NODE_DISEASE, dname))
                disease_seen.add(did)

        # Drug edges — drugAndClinicalCandidates has no pagination args
        for row in (data.get("drugAndClinicalCandidates") or {}).get("rows", []):
            drug_info = row.get("drug", {}) or {}
            drug_id   = drug_info.get("id", "")
            drug_name = str(drug_info.get("name", "")).lower().strip()
            phase     = row.get("maxClinicalStage", "PRECLINICAL")
            moa_rows  = (drug_info.get("mechanismsOfAction") or {}).get("rows", [])
            moa       = moa_rows[0].get("mechanismOfAction", "") if moa_rows else ""
            dis_names = [d["disease"]["name"] for d in row.get("diseases", []) if d.get("disease")]
            score     = _PHASE_SCORE.get(phase, 0.3)
            if not drug_name:
                continue
            edges.append(_edge(drug_name, NODE_DRUG, EDGE_TARGETS, gene, NODE_GENE, score,
                               DB_OPEN_TARGETS,
                               {"moa": moa, "phase": phase, "diseases": dis_names[:3]}))
            if drug_name not in drug_seen:
                nodes.append(_node(drug_name, NODE_DRUG, drug_info.get("name", drug_name)))
                drug_seen.add(drug_name)

            # drug → disease (indicated_for) — EFO IDs from the diseases list on this row
            for d_entry in row.get("diseases", []):
                d_obj = d_entry.get("disease") if isinstance(d_entry, dict) else None
                if not d_obj:
                    continue
                d_id   = d_obj.get("id", "")
                d_name = d_obj.get("name", "")
                if not d_id:
                    continue
                edges.append(_edge(drug_name, NODE_DRUG, EDGE_INDICATED_FOR,
                                   d_id, NODE_DISEASE, score, DB_OPEN_TARGETS,
                                   {"via_gene": gene, "phase": phase}))
                if d_id not in disease_seen:
                    nodes.append(_node(d_id, NODE_DISEASE, d_name))
                    disease_seen.add(d_id)

        # Pathway edges — pathways is a flat list: [{pathwayId, pathway}, ...]
        for row in (data.get("pathways") or []):
            pid   = row.get("pathwayId", "")
            pname = row.get("pathway", "")
            if not pid:
                continue
            edges.append(_edge(gene, NODE_GENE, EDGE_PARTICIPATES_IN, pid, NODE_PATHWAY, 1.0,
                               DB_OPEN_TARGETS))
            if pid not in pathway_seen:
                nodes.append(_node(pid, NODE_PATHWAY, pname))
                pathway_seen.add(pid)

    print(f"  Open Targets ({len(symbols)} genes): {len(edges):,} edges, "
          f"{len(disease_seen)} diseases, {len(drug_seen)} drugs")
    return edges, nodes


# ── Source 7: OmniPath PPI ────────────────────────────────────────────────────

def ingest_omnipath(symbols: list[str]) -> tuple[list[dict], list[dict]]:
    """
    Gene–gene interaction edges from OmniPath (causal signaling network).
    Queries both directions:
      - sources=...  → downstream edges (gene signals to others)
      - targets=...  → upstream edges (what regulates the gene)
    This yields a connected subgraph rather than a star from each seed gene.
    """
    sym_str = ",".join(s.upper() for s in symbols)
    base = "https://omnipathdb.org/interactions?datasets=omnipath&directed=1&genesymbols=1&format=json"

    raw: list[dict] = []
    for param in (f"sources={sym_str}", f"targets={sym_str}"):
        try:
            resp = requests.get(f"{base}&{param}", timeout=30)
            resp.raise_for_status()
            raw.extend(resp.json())
        except Exception as e:
            print(f"  [WARN] OmniPath ({param[:20]}…): {e}")

    # Deduplicate by (source, target) pair
    seen_pairs: set = set()
    edges, nodes = [], []
    gene_seen: set = set()
    for r in raw:
        src = str(r.get("source_genesymbol", "")).upper().strip()
        tgt = str(r.get("target_genesymbol", "")).upper().strip()
        if not src or not tgt or (src, tgt) in seen_pairs:
            continue
        seen_pairs.add((src, tgt))
        stim = bool(r.get("consensus_stimulation") or r.get("is_stimulation"))
        inhi = bool(r.get("consensus_inhibition") or r.get("is_inhibition"))
        score = 0.8 if (stim or inhi) else 0.6
        etype = EDGE_ACTIVATES if stim else (EDGE_INHIBITS if inhi else EDGE_INTERACTS_WITH)
        edges.append(_edge(src, NODE_GENE, etype, tgt, NODE_GENE, score, DB_OMNIPATH,
                           {"stimulation": int(stim), "inhibition": int(inhi)}))
        for g in (src, tgt):
            if g not in gene_seen:
                nodes.append(_node(g, NODE_GENE, g))
                gene_seen.add(g)

    print(f"  OmniPath: {len(edges):,} interaction edges (bidirectional)")
    return edges, nodes


# ── GTEx snRNA-seq cell-type edges ────────────────────────────────────────────

def ingest_scrna_celltypes() -> tuple[list[dict], list[dict]]:
    """
    gene → cell_type expressed_in_celltype edges from precomputed snRNA-seq parquets.
    Uses top 5 cell types per gene by mean expression.
    """
    pqs = [
        os.path.join(DATA_DIR, "gtex_scrna_atlas_expr.parquet"),
        os.path.join(DATA_DIR, "gtex_scrna_immune_expr.parquet"),
    ]
    available = [p for p in pqs if os.path.exists(p)]
    if not available:
        print("  SKIP snRNA-seq cell types: precomputed parquets not found")
        return [], []

    edges, nodes = [], []
    ct_seen = set()

    for pq in available:
        df = pl.read_parquet(pq)
        for gene_sym, grp in df.group_by("gene_symbol"):
            gene = str(gene_sym).upper().strip()
            top = grp.sort("mean_expr", descending=True).head(5)
            vals = top["mean_expr"].to_list()
            normed = _minmax_series(vals)
            for score, row in zip(normed, top.to_dicts()):
                ct_key = str(row["cell_type"]).lower().strip()
                edges.append(_edge(gene, NODE_GENE, "expressed_in_celltype",
                                   ct_key, NODE_CELL_TYPE, round(score, 4),
                                   "gtex_scrna", {"tissue": row["tissue"]}))
                if ct_key not in ct_seen:
                    nodes.append(_node(ct_key, NODE_CELL_TYPE, row["cell_type"]))
                    ct_seen.add(ct_key)

    print(f"  snRNA-seq: {len(edges):,} cell-type edges, {len(ct_seen)} cell types")
    return edges, nodes



# ── P2: Derive pathway → disease edges ───────────────────────────────────────

def derive_pathway_disease_edges(all_edges: list[dict]) -> list[dict]:
    """
    For every gene that has both pathway (participates_in) and disease (associated_with)
    edges, assert pathway -[implicated_in]-> disease scored at min(pw_score, dis_score).
    This turns the cross-join inference in extract_chains() into a real graph edge.
    """
    from collections import defaultdict

    gene_pathways: dict[str, list[tuple]] = defaultdict(list)
    gene_diseases:  dict[str, list[tuple]] = defaultdict(list)

    for e in all_edges:
        if e["edge_type"] == EDGE_PARTICIPATES_IN and e["source_type"] == NODE_GENE:
            gene_pathways[e["source_id"]].append((e["target_id"], e["evidence_score"]))
        elif e["edge_type"] == EDGE_ASSOCIATED_WITH and e["source_type"] == NODE_GENE:
            gene_diseases[e["source_id"]].append((e["target_id"], e["evidence_score"]))

    derived: list[dict] = []
    seen: set = set()
    for gene, pathways in gene_pathways.items():
        diseases = gene_diseases.get(gene, [])
        if not diseases:
            continue
        for (pw_id, pw_score) in pathways:
            for (dis_id, dis_score) in diseases:
                key = (pw_id, dis_id)
                if key in seen:
                    continue
                seen.add(key)
                derived.append(_edge(
                    pw_id, NODE_PATHWAY, EDGE_IMPLICATED_IN,
                    dis_id, NODE_DISEASE,
                    round(min(float(pw_score), float(dis_score)), 4),
                    "derived",
                    {"via_gene": gene},
                ))

    print(f"  Derived pathway→disease edges: {len(derived):,}")
    return derived


# ── Master build ──────────────────────────────────────────────────────────────

def build():
    t_start = time.time()
    print("=== Gene Target Knowledge Graph — Build ===\n")

    all_edges: list[dict] = []
    all_nodes: list[dict] = []

    def run(label, fn, *args):
        print(f"[{label}]")
        t0 = time.time()
        e, n = fn(*args)
        all_edges.extend(e)
        all_nodes.extend(n)
        print(f"  → {len(e):,} edges, {len(n):,} nodes  ({time.time()-t0:.1f}s)\n")

    run("1/8 HPA IHC",         ingest_hpa_ihc)
    run("2/8 HPA MS",          ingest_hpa_ms)
    run("3/8 GTEx bulk",       ingest_gtex)
    run("4/8 DGIdb",           ingest_dgidb)
    run("5/8 Reactome",        ingest_reactome)
    run("6/8 snRNA-seq",       ingest_scrna_celltypes)
    run("7/8 Open Targets",    ingest_open_targets, SEED_GENES)
    run("8/8 OmniPath",        ingest_omnipath, SEED_GENES)

    print("[9/9 Derived] pathway→disease edges ...")
    all_edges.extend(derive_pathway_disease_edges(all_edges))

    print("Building DataFrames and deduplicating ...")

    # ── Edges ─────────────────────────────────────────────────────────────────
    df_edges = (
        pl.DataFrame(all_edges)
        .unique(subset=["source_id", "edge_type", "target_id", "source_db"])
        .cast({"evidence_score": pl.Float32})
    )

    # ── Nodes ─────────────────────────────────────────────────────────────────
    df_nodes = (
        pl.DataFrame(all_nodes)
        .unique(subset=["node_id", "node_type"], keep="first")
    )

    print(f"  Edges: {len(df_edges):,}  |  Nodes: {len(df_nodes):,}")

    # Write parquets
    df_edges.write_parquet(EDGES_PQ, compression="zstd")
    df_nodes.write_parquet(NODES_PQ, compression="zstd")
    print(f"  Written: {EDGES_PQ}")
    print(f"  Written: {NODES_PQ}")

    # No gene_agent.db: views saved in a .db file keep the absolute build-time
    # paths and break when the repo moves. The loader builds
    # them in memory at connect time instead.

    elapsed = time.time() - t_start
    print(f"\n=== Build complete in {elapsed:.0f}s ===")

    # Quick sanity — EGFR chains
    print("\nSanity check — EGFR edges by type:")
    con = duckdb.connect()
    df = con.execute(
        f"""SELECT edge_type, source_db, count(*) n
            FROM '{EDGES_PQ}'
            WHERE source_id = 'EGFR' OR target_id = 'EGFR'
            GROUP BY 1, 2 ORDER BY 3 DESC LIMIT 10"""
    ).df()
    print(df.to_string(index=False))
    con.close()


if __name__ == "__main__":
    build()
