"""
Genome-wide Open Targets ingestion from the OT bulk parquet release.

Why this exists
---------------
`ingestion/build_graph.py` fetches Open Targets data one gene at a time over the
GraphQL API (the `SEED_GENES` list — 20 genes). That is fine for a demo but caps
the knowledge graph's disease/drug coverage at ~33 genes. This script replaces
that step with the OT bulk download (Parquet on EBI FTP), giving genome-wide
coverage in ~10-15 min instead of ~3 h of API calls.

What it produces (canonical KG schema, identical to build_graph.py)
-------------------------------------------------------------------
  gene  -[associated_with]-> disease     (from association_overall_direct)
  drug  -[inhibits|activates|modulates]-> gene  (from drug_mechanism_of_action)
  drug  -[indicated_for]-> disease        (from clinical_indication)
  pathway -[implicated_in]-> disease      (derived, capped — see TOP_K)

It MERGES into the existing edges/nodes parquets:
  * keeps every non-Open-Targets edge already built (Reactome, HPA, GTEx, DGIdb,
    OmniPath, snRNA-seq) — so pathway/expression coverage is untouched
  * drops the old `source_db='open_targets'` and `source_db='derived'` rows and
    rebuilds them genome-wide
  * re-derives pathway->disease edges, capped at TOP_K pathways x TOP_K diseases
    per gene to prevent the combinatorial blow-up flagged in scoping
  * collapses salt forms onto their parent molecule (OT drug_molecule.parentId),
    e.g. "afatinib dimaleate" -> "afatinib", for OT edges and for DGIdb edges
    already in the KG, and drops the orphaned salt nodes

Safety
------
  * Reads the OT bulk remotely via DuckDB httpfs — nothing is written outside
    data/. Source parquets (hpa/gtex/dgidb/reactome) are never touched.
  * Backs up edges.parquet / nodes.parquet to data/archive/*.bak-YYYYmmdd-HHMMSS
    before every write.
  * `--dry-run` reports all counts and writes nothing.

Run from gene_agent/:
    python ingestion/build_ot_bulk.py --dry-run     # report only
    python ingestion/build_ot_bulk.py               # build + merge
"""
import os
import re
import sys
import shutil
import time
import argparse
import urllib.request

import duckdb

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from graph.schema import PHASE_SCORE

# ── Config ──────────────────────────────────────────────────────────────────
OT_RELEASE   = "26.03"
OT_BASE      = f"https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/{OT_RELEASE}/output/"

DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
EDGES_PQ = os.path.join(DATA_DIR, "edges.parquet")
NODES_PQ = os.path.join(DATA_DIR, "nodes.parquet")

# Coverage / capping knobs (see scoping)
BIOTYPE      = "protein_coding"   # gene universe; set "" to keep all OT targets
DISEASE_CAP  = 50                 # max disease edges per gene
MIN_SCORE    = 0.1                # drop disease associations below this
TOP_K        = 10                 # pathway x disease cap per gene for implicated_in

# Stage weights come from graph.schema.PHASE_SCORE, shared with graph/chains.py.


# ── Remote file discovery ────────────────────────────────────────────────────

CACHE_DIR = os.path.join(DATA_DIR, "ot_bulk", OT_RELEASE)


def _remote_files(dataset: str) -> list[str]:
    """List parquet file names under a dataset directory on the FTP.
    Handles both `part-*.parquet` (multi-file) and `<name>.parquet` (single)."""
    listing = urllib.request.urlopen(OT_BASE + dataset + "/", timeout=30).read().decode()
    parts = sorted(set(re.findall(r'part-[^"]+\.parquet', listing)))
    if not parts:
        parts = sorted(set(re.findall(r'[A-Za-z_]+\.parquet', listing)))
    if not parts:
        raise RuntimeError(f"No parquet files found under {dataset}/")
    return parts


def _ensure_local(dataset: str, retries: int = 4) -> list[str]:
    """Download every parquet part of `dataset` into the local cache (skipping
    files already present and complete) and return the local file paths.

    httpfs over many remote files is flaky for the 600 MB association set, so we
    materialise locally once; the cache lives under data/ (gitignored)."""
    files = _remote_files(dataset)
    out_dir = os.path.join(CACHE_DIR, dataset)
    os.makedirs(out_dir, exist_ok=True)
    local_paths = []
    for i, fname in enumerate(files):
        url = OT_BASE + dataset + "/" + fname
        dst = os.path.join(out_dir, fname)
        local_paths.append(dst)
        # skip if already downloaded and non-empty
        if os.path.exists(dst) and os.path.getsize(dst) > 0:
            continue
        for attempt in range(1, retries + 1):
            try:
                tmp = dst + ".part"
                with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as fh:
                    shutil.copyfileobj(r, fh, length=1 << 20)
                os.replace(tmp, dst)
                print(f"    {dataset}: {i+1}/{len(files)} "
                      f"({os.path.getsize(dst)//1024//1024} MB)", flush=True)
                break
            except Exception as e:
                if attempt == retries:
                    raise RuntimeError(f"Failed to download {url} after {retries} tries: {e}")
                time.sleep(2 * attempt)
    return local_paths


# ── SQL fragments ────────────────────────────────────────────────────────────

# action type → edge_type
_INHIBIT = ("INHIBITOR", "ANTAGONIST", "BLOCKER", "ANTISENSE INHIBITOR",
            "RNAI INHIBITOR", "NEGATIVE MODULATOR", "NEGATIVE ALLOSTERIC MODULATOR",
            "INVERSE AGONIST", "DEGRADER", "DISRUPTING AGENT", "ALLOSTERIC ANTAGONIST",
            "GENE EDITING NEGATIVE MODULATOR", "PROTEOLYTIC ENZYME", "HYDROLYTIC ENZYME")
_ACTIVATE = ("AGONIST", "ACTIVATOR", "PARTIAL AGONIST", "POSITIVE ALLOSTERIC MODULATOR",
             "POSITIVE MODULATOR", "OPENER", "RELEASING AGENT")


def _sql_list(values) -> str:
    return "(" + ",".join(f"'{v}'" for v in values) + ")"


def _phase_case(col: str) -> str:
    """Map a raw OT clinical stage string to a canonical phase key."""
    return f"""
      CASE
        WHEN {col} IN ('APPROVAL','APPROVED','PREAPPROVAL') THEN 'APPROVED'
        WHEN {col} = 'PHASE_4'                              THEN 'PHASE_4'
        WHEN {col} IN ('PHASE_3','PHASE_2_3')              THEN 'PHASE_3'
        WHEN {col} IN ('PHASE_2','PHASE_1_2')              THEN 'PHASE_2'
        WHEN {col} IN ('PHASE_1','EARLY_PHASE_1')          THEN 'PHASE_1'
        ELSE 'PRECLINICAL'
      END"""


def _phase_score_case(col: str) -> str:
    """SQL CASE mapping a raw stage to its weight, generated from PHASE_SCORE
    so ingest and chain scoring cannot drift apart."""
    whens = " ".join(f"WHEN '{k}' THEN {v}" for k, v in PHASE_SCORE.items()
                     if k != "PRECLINICAL")
    return f"""
      CASE {_phase_case(col)}
        {whens} ELSE {PHASE_SCORE['PRECLINICAL']} END"""


# ── Build ────────────────────────────────────────────────────────────────────

def build(dry_run: bool = False):
    t0 = time.time()
    print(f"=== Genome-wide Open Targets build (release {OT_RELEASE}) ===\n")

    if not os.path.exists(EDGES_PQ) or not os.path.exists(NODES_PQ):
        sys.exit(f"ERROR: existing KG not found at {EDGES_PQ}. Run build_graph.py first.")

    con = duckdb.connect()
    con.execute("SET enable_progress_bar=false;")

    print(f"Downloading OT bulk to {CACHE_DIR} (cached; skips existing) …")
    u_target  = _ensure_local("target")
    u_disease = _ensure_local("disease")
    u_drug    = _ensure_local("drug_molecule")
    u_moa     = _ensure_local("drug_mechanism_of_action")
    u_ind     = _ensure_local("clinical_indication")
    u_assoc   = _ensure_local("association_overall_direct")   # largest, last
    print(f"  target={len(u_target)}  assoc={len(u_assoc)}  disease={len(u_disease)}  "
          f"drug={len(u_drug)}  moa={len(u_moa)}  indication={len(u_ind)} files\n")

    # ── Reference views ──────────────────────────────────────────────────────
    biotype_pred = f"WHERE biotype = '{BIOTYPE}'" if BIOTYPE else ""
    con.execute(f"""
        CREATE TEMP TABLE t_target AS
        SELECT id AS ensg, upper(approvedSymbol) AS sym
        FROM read_parquet({u_target})
        {biotype_pred} {'AND' if BIOTYPE else 'WHERE'} approvedSymbol IS NOT NULL
    """)
    n_genes = con.execute("SELECT count(DISTINCT sym) FROM t_target").fetchone()[0]
    print(f"Gene universe ({BIOTYPE or 'all'}): {n_genes:,} symbols")

    con.execute(f"""
        CREATE TEMP TABLE d_disease AS
        SELECT id AS efo, name FROM read_parquet({u_disease}) WHERE name IS NOT NULL
    """)
    # Salt forms (e.g. AFATINIB DIMALEATE) are separate molecules in OT, linked
    # to the active parent by parentId. Key every molecule by its parent's name
    # so a drug and its salts become one node. Children whose parent is absent
    # from drug_molecule keep their own name. `stage` stays per molecule; the
    # dedupe below keeps the highest-stage edge when parent and salt collide.
    con.execute(f"""
        CREATE TEMP TABLE d_drug AS
        SELECT m.id                            AS chembl,
               lower(coalesce(p.name, m.name)) AS dname,
               coalesce(p.name, m.name)        AS disp,
               m.maximumClinicalStage          AS stage
        FROM read_parquet({u_drug}) m
        LEFT JOIN read_parquet({u_drug}) p ON m.parentId = p.id AND p.name IS NOT NULL
        WHERE m.name IS NOT NULL
    """)
    # child name → parent name, used to remap DGIdb drug nodes (keyed by
    # lowercase name) already in the KG. min() makes rare name collisions stable.
    con.execute("""
        CREATE TEMP TABLE salt_map AS
        SELECT lower(m.name) AS child, min(dd.dname) AS parent, min(dd.disp) AS parent_disp
        FROM d_drug dd JOIN read_parquet({u}) m ON m.id = dd.chembl
        WHERE lower(m.name) <> dd.dname
        GROUP BY 1
    """.format(u=u_drug))
    n_salt = con.execute("SELECT count(*) FROM salt_map").fetchone()[0]
    print(f"Salt/child forms mapped to parent: {n_salt:,}")

    # ── 1. gene → disease (associated_with), capped + score-filtered ──────────
    print("\n[1/4] gene → disease (associated_with) …")
    con.execute(f"""
        CREATE TEMP TABLE e_assoc AS
        WITH ranked AS (
          SELECT t.sym AS gene, a.diseaseId AS dis,
                 CAST(a.associationScore AS DOUBLE) AS score,
                 row_number() OVER (PARTITION BY t.sym
                                    ORDER BY a.associationScore DESC, a.diseaseId) AS rn
          FROM read_parquet({u_assoc}) a
          JOIN t_target t ON a.targetId = t.ensg
          WHERE a.associationScore >= {MIN_SCORE}
        )
        SELECT gene AS source_id, 'gene' AS source_type, 'associated_with' AS edge_type,
               dis AS target_id, 'disease' AS target_type,
               score AS evidence_score, 'open_targets' AS source_db,
               '{{}}' AS metadata_json
        FROM ranked WHERE rn <= {DISEASE_CAP}
    """)
    n_assoc = con.execute("SELECT count(*) FROM e_assoc").fetchone()[0]
    print(f"  {n_assoc:,} disease edges (cap {DISEASE_CAP}, score >= {MIN_SCORE})")

    # ── 2. drug → gene (mechanism of action) ─────────────────────────────────
    print("[2/4] drug → gene (mechanism of action) …")
    con.execute(f"""
        CREATE TEMP TABLE e_moa AS
        WITH expanded AS (
          SELECT chembl, ensg, m.actionType AS at, m.mechanismOfAction AS moa
          FROM read_parquet({u_moa}) m,
               UNNEST(m.chemblIds) AS u1(chembl),
               UNNEST(m.targets)   AS u2(ensg)
        )
        SELECT dd.dname AS source_id, 'drug' AS source_type,
               CASE
                 WHEN x.at IN {_sql_list(_INHIBIT)}  THEN 'inhibits'
                 WHEN x.at IN {_sql_list(_ACTIVATE)} THEN 'activates'
                 ELSE 'modulates'
               END AS edge_type,
               t.sym AS target_id, 'gene' AS target_type,
               {_phase_score_case('dd.stage')} AS evidence_score,
               'open_targets' AS source_db,
               json_object('moa', x.moa, 'phase', {_phase_case('dd.stage')},
                           'action', x.at) AS metadata_json
        FROM expanded x
        JOIN d_drug   dd ON x.chembl = dd.chembl
        JOIN t_target t  ON x.ensg   = t.ensg
    """)
    n_moa = con.execute("SELECT count(*) FROM e_moa").fetchone()[0]
    print(f"  {n_moa:,} drug→gene edges")

    # ── 3. drug → disease (indicated_for) ────────────────────────────────────
    print("[3/4] drug → disease (indicated_for) …")
    con.execute(f"""
        CREATE TEMP TABLE e_ind AS
        SELECT dd.dname AS source_id, 'drug' AS source_type, 'indicated_for' AS edge_type,
               ci.diseaseId AS target_id, 'disease' AS target_type,
               {_phase_score_case('ci.maxClinicalStage')} AS evidence_score,
               'open_targets' AS source_db,
               json_object('phase', {_phase_case('ci.maxClinicalStage')}) AS metadata_json
        FROM read_parquet({u_ind}) ci
        JOIN d_drug dd ON ci.drugId = dd.chembl
        WHERE ci.diseaseId IS NOT NULL
    """)
    n_ind = con.execute("SELECT count(*) FROM e_ind").fetchone()[0]
    print(f"  {n_ind:,} drug→disease edges")

    # ── Existing KG (everything except old OT + derived) ─────────────────────
    # Non-OT drug edges (DGIdb) are remapped through salt_map as well.
    con.execute(f"""
        CREATE TEMP TABLE e_keep AS
        SELECT CASE WHEN e.source_type = 'drug' AND s.parent IS NOT NULL
                    THEN s.parent ELSE e.source_id END AS source_id,
               e.source_type, e.edge_type, e.target_id, e.target_type,
               e.evidence_score, e.source_db, e.metadata_json
        FROM read_parquet('{EDGES_PQ}') e
        LEFT JOIN salt_map s ON e.source_type = 'drug' AND e.source_id = s.child
        WHERE e.source_db NOT IN ('open_targets', 'derived')
          -- DGIdb rows whose gene/drug is the literal string 'NULL'
          AND e.source_id <> 'NULL' AND e.target_id <> 'NULL'
    """)
    n_remap = con.execute(f"""
        SELECT count(*) FROM read_parquet('{EDGES_PQ}') e JOIN salt_map s
          ON e.source_type = 'drug' AND e.source_id = s.child
        WHERE e.source_db NOT IN ('open_targets', 'derived')""").fetchone()[0]
    n_keep = con.execute("SELECT count(*) FROM e_keep").fetchone()[0]
    print(f"\nKept {n_keep:,} existing non-OT edges (Reactome/HPA/GTEx/DGIdb/OmniPath/scRNA); "
          f"{n_remap:,} drug edges remapped salt → parent")

    # ── 4. pathway → disease (implicated_in), capped TOP_K x TOP_K ───────────
    print(f"[4/4] pathway → disease (implicated_in), capped {TOP_K}×{TOP_K}/gene …")
    con.execute(f"""
        CREATE TEMP TABLE e_implicated AS
        WITH pw_size AS (
          SELECT target_id AS pw, count(*) AS n_genes
          FROM e_keep WHERE edge_type = 'participates_in' GROUP BY 1
        ),
        -- Reactome edges all score 1.0: break ties by pathway size (smallest,
        -- i.e. most specific, first) then ID, matching graph/chains.py.
        pw AS (
          SELECT e.source_id AS gene, e.target_id AS pw, e.evidence_score AS s,
                 row_number() OVER (PARTITION BY e.source_id
                                    ORDER BY e.evidence_score DESC, z.n_genes, e.target_id) rn
          FROM e_keep e JOIN pw_size z ON z.pw = e.target_id
          WHERE e.edge_type = 'participates_in' AND e.source_type = 'gene'
        ),
        dis AS (
          SELECT source_id AS gene, target_id AS dis, evidence_score AS s,
                 row_number() OVER (PARTITION BY source_id
                                    ORDER BY evidence_score DESC, target_id) rn
          FROM e_assoc
        ),
        joined AS (
          SELECT pw.pw, dis.dis, LEAST(pw.s, dis.s) AS score, pw.gene,
                 row_number() OVER (PARTITION BY pw.pw, dis.dis
                                    ORDER BY LEAST(pw.s, dis.s) DESC, pw.gene) AS dedup_rn
          FROM pw JOIN dis ON pw.gene = dis.gene
          WHERE pw.rn <= {TOP_K} AND dis.rn <= {TOP_K}
        )
        SELECT pw AS source_id, 'pathway' AS source_type, 'implicated_in' AS edge_type,
               dis AS target_id, 'disease' AS target_type,
               score AS evidence_score, 'derived' AS source_db,
               json_object('via_gene', gene) AS metadata_json
        FROM joined WHERE dedup_rn = 1
    """)
    n_impl = con.execute("SELECT count(*) FROM e_implicated").fetchone()[0]
    print(f"  {n_impl:,} pathway→disease edges")

    # ── Final edge table ─────────────────────────────────────────────────────
    con.execute("""
        CREATE TEMP TABLE final_edges AS
        SELECT source_id, source_type, edge_type, target_id, target_type,
               CAST(evidence_score AS FLOAT) AS evidence_score, source_db, metadata_json
        FROM (
          SELECT * FROM e_keep
          UNION ALL SELECT * FROM e_assoc
          UNION ALL SELECT * FROM e_moa
          UNION ALL SELECT * FROM e_ind
          UNION ALL SELECT * FROM e_implicated
        )
        -- Parent and salt rows now share a key: keep the highest-scoring
        -- (highest-stage) one, with a stable tie-break.
        QUALIFY row_number() OVER (
          PARTITION BY source_id, edge_type, target_id, source_db
          ORDER BY evidence_score DESC, metadata_json) = 1
    """)
    n_final = con.execute("SELECT count(*) FROM final_edges").fetchone()[0]

    # ── Final node table ─────────────────────────────────────────────────────
    con.execute(f"""
        CREATE TEMP TABLE new_nodes AS
        SELECT DISTINCT sym AS node_id, 'gene' AS node_type, sym AS name, '' AS synonyms
        FROM t_target
        UNION ALL
        SELECT DISTINCT d.efo, 'disease', d.name, ''
        FROM d_disease d
        WHERE d.efo IN (SELECT target_id FROM e_assoc
                        UNION SELECT target_id FROM e_ind
                        UNION SELECT target_id FROM e_implicated)
        UNION ALL
        SELECT DISTINCT dd.dname, 'drug', dd.disp, ''
        FROM d_drug dd
        WHERE dd.dname IN (SELECT source_id FROM e_moa
                           UNION SELECT source_id FROM e_ind)
        UNION ALL
        -- parents introduced by remapping DGIdb salt names
        SELECT DISTINCT s.parent, 'drug', s.parent_disp, ''
        FROM salt_map s
        WHERE s.parent IN (SELECT source_id FROM e_keep WHERE source_type = 'drug')
    """)
    # New nodes take precedence (parent display names); salt drug nodes that
    # were remapped are dropped from the old node table.
    con.execute(f"""
        CREATE TEMP TABLE final_nodes AS
        SELECT node_id, node_type, name, synonyms FROM (
          SELECT *, 0 AS pri FROM new_nodes
          UNION ALL
          SELECT *, 1 AS pri FROM read_parquet('{NODES_PQ}') o
          WHERE NOT (o.node_type = 'drug'
                     AND o.node_id IN (SELECT child FROM salt_map)
                     AND o.node_id NOT IN (SELECT source_id FROM final_edges
                                           WHERE source_type = 'drug'))
        )
        QUALIFY row_number() OVER (PARTITION BY node_id, node_type ORDER BY pri, name) = 1
    """)
    n_nodes = con.execute("SELECT count(*) FROM final_nodes").fetchone()[0]

    # ── Report ───────────────────────────────────────────────────────────────
    print("\n── Final edge counts by type ──")
    print(con.execute("""SELECT edge_type, count(*) n FROM final_edges
                         GROUP BY 1 ORDER BY 2 DESC""").df().to_string(index=False))
    n_dgenes = con.execute(
        "SELECT count(DISTINCT source_id) FROM final_edges "
        "WHERE edge_type = 'associated_with'"
    ).fetchone()[0]
    print(f"\nTotal edges: {n_final:,}   Total nodes: {n_nodes:,}")
    print(f"Genes with disease edges: {n_dgenes:,}")

    if dry_run:
        print(f"\n[dry-run] No files written. ({time.time()-t0:.0f}s)")
        con.close()
        return

    # ── Backup + write ───────────────────────────────────────────────────────
    # Timestamped so each rebuild keeps the state it replaced (a fixed *.bak
    # name was only written once and then silently left stale).
    stamp = time.strftime("%Y%m%d-%H%M%S")
    for p in (EDGES_PQ, NODES_PQ):
        if os.path.exists(p):
            bak = os.path.join(DATA_DIR, "archive", f"{os.path.basename(p)}.bak-{stamp}")
            os.makedirs(os.path.dirname(bak), exist_ok=True)
            shutil.copy2(p, bak)
            print(f"  backed up {os.path.basename(p)} → archive/{os.path.basename(bak)}")

    con.execute(f"COPY final_edges TO '{EDGES_PQ}' (FORMAT parquet, COMPRESSION zstd)")
    con.execute(f"COPY final_nodes TO '{NODES_PQ}' (FORMAT parquet, COMPRESSION zstd)")
    print(f"\n  written {EDGES_PQ}")
    print(f"  written {NODES_PQ}")

    con.close()
    # No gene_agent.db: graph/loader.get_connection builds the views in memory
    # (a saved .db keeps absolute paths and breaks on a repo move, #13).
    print(f"\n=== Done in {time.time()-t0:.0f}s ===")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true", help="report counts, write nothing")
    args = ap.parse_args()
    build(dry_run=args.dry_run)
