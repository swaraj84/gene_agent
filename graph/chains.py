"""
Mechanistic chain extraction: Gene → Pathway → Disease → Drug

Primary algorithm (graph traversal, top_k defaults to 5):
  1. Top-K pathways for the gene (evidence score, then smallest pathway first)
  2. Top-K diseases for the gene (association score), skipping broad grouping
     terms such as "cancer" / "neoplasm" (graph.schema.BROAD_DISEASE_TERMS)
  3. Drugs targeting the gene (clinical stage, then evidence score)
  4. Keep only chains where every link is a real KG edge:
       gene → pathway -[implicated_in]-> disease <-[indicated_for]- drug
     score = log-sum of the link scores plus the drug's clinical-stage weight

Fallback (KGs without the derived implicated_in / indicated_for edges):
  cross-join the top-K of each layer through the gene hub; these chains are
  tagged evidence_type="inferred".

Every ranking has an explicit tie-break (pathway size, then ID / name) so the
output is identical across processes — Reactome participates_in edges all
score 1.0, and DuckDB returns tied rows in parallel-scan order otherwise.
"""
import os, json, math
import duckdb
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from graph.loader import _con, kg_available
from graph.schema import PHASE_SCORE as _PHASE_SCORE, BROAD_DISEASE_TERMS

DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))

# All Reactome participates_in edges score 1.0, so evidence alone is a complete
# tie. Break it by pathway size, smallest first: specific pathways ("Signaling
# by EGFR") rank above top-level hubs ("Signal Transduction", "Disease").
_PATHWAY_QUERY = """
    WITH sz AS (
        SELECT target_id, count(*) AS n_genes
        FROM edges WHERE edge_type = 'participates_in' GROUP BY 1)
    SELECT e.target_id AS pathway_id, n.name AS pathway_name,
           e.evidence_score AS {score_col}
    FROM edges e
    JOIN nodes n ON e.target_id = n.node_id
    JOIN sz      ON sz.target_id = e.target_id
    WHERE e.source_id = ? AND e.edge_type = 'participates_in'
    ORDER BY e.evidence_score DESC, sz.n_genes ASC, e.target_id
    LIMIT {limit}"""

# Drug pool for a gene. source_type = 'drug' is required: OmniPath gene→gene
# relations reuse the activates/inhibits edge types, so without it upstream
# regulator genes (e.g. ABL1 for MYC) are returned as "drugs".
# n_sources = independent databases (Open Targets, DGIdb) reporting the
# drug→gene link; used as the evidence-based tie-break between equal chains.
# Ordered by clinical stage first, then evidence, then name/ID for stability.
_DRUG_QUERY = """
    WITH src AS (
        SELECT source_id, count(DISTINCT source_db) AS n_sources
        FROM edges
        WHERE target_id = ? AND source_type = 'drug'
          AND edge_type IN ('inhibits', 'targets', 'modulates', 'activates')
        GROUP BY 1)
    SELECT e.source_id AS drug_id, n.name AS drug_name,
           e.evidence_score AS {score_col},
           JSON_EXTRACT_STRING(e.metadata_json, '$.moa')   AS moa,
           JSON_EXTRACT_STRING(e.metadata_json, '$.phase') AS phase,
           src.n_sources
    FROM edges e JOIN nodes n ON e.source_id = n.node_id AND n.node_type = 'drug'
    JOIN src ON src.source_id = e.source_id
    WHERE e.target_id = ?
      AND e.source_type = 'drug'
      AND e.edge_type IN ('inhibits', 'targets', 'modulates', 'activates')
    ORDER BY
      CASE JSON_EXTRACT_STRING(e.metadata_json, '$.phase')
        WHEN 'APPROVED'    THEN 0
        WHEN 'APPROVAL'    THEN 0
        WHEN 'PHASE_4'     THEN 1
        WHEN 'PHASE_3'     THEN 2
        WHEN 'PHASE_2'     THEN 3
        WHEN 'PHASE_1'     THEN 4
        WHEN 'PRECLINICAL' THEN 5
        ELSE 6 END,
      e.evidence_score DESC, n.name, e.source_id
    LIMIT {limit}"""


def extract_chains(gene_id: str, top_k: int = 5) -> list[dict]:
    """
    Returns ranked mechanistic chains:
    {gene, pathway, disease, drug, drug_moa, phase, chain_score, evidence_type,
     other_pathways}

    top_k controls how many pathways and diseases are fetched per layer.
    max_chains is derived as top_k² so the output scales with the slider.
    Each (disease, drug) pair appears once, through its best pathway; other
    pathways reaching that disease are listed in other_pathways. At most
    max(2, top_k // 3) drugs are kept per disease.
    Scoring summary: README.md, "How chains are scored".

    Primary path (when indicated_for + implicated_in edges are present):
      Gene → pathway -[implicated_in]-> disease <-[indicated_for]- drug
      Every link is a real KG edge — evidence-based traversal.

    Fallback path (older KGs without derived edges):
      Three independent fan-outs cross-joined through the gene hub.

    chain_score uses log-sum for discriminability at low evidence values:
      log(gene→pathway) + log(pathway→disease) + log(drug→disease) + log(drug stage)
    Clinical stage therefore enters twice, by design: the drug→disease edge
    score is the stage reached *for that indication*, while the last term is
    the drug's highest stage overall. Both use graph.schema.PHASE_SCORE.
    """
    if not kg_available():
        return []

    top_k = max(3, min(top_k, 20))        # clamp to safe range
    # Diversity cap: keep at most max(2, K // 3) distinct drugs per disease so the
    # top-scoring disease can't fill the list (2 up to K = 8, then 3, then 4 at
    # K = 12). With K diseases this keeps at most K * cap chains, always below
    # max_chains (K²), which is only a safety ceiling.
    max_chains = top_k * top_k
    _max_per_disease = max(2, top_k // 3)

    con = _con()

    # ── Shared lookups ────────────────────────────────────────────────────────
    pathways = con.execute(
        _PATHWAY_QUERY.format(score_col="evidence_score", limit=top_k),
        [gene_id],
    ).df()

    # Broad grouping terms are skipped so the K slots go to specific diseases.
    _broad = sorted(BROAD_DISEASE_TERMS)
    diseases = con.execute(
        f"""SELECT e.target_id AS disease_id, n.name AS disease_name, e.evidence_score
           FROM edges e JOIN nodes n ON e.target_id = n.node_id
           WHERE e.source_id = ? AND e.edge_type = 'associated_with'
             AND e.target_id NOT IN ({",".join(["?"] * len(_broad))})
           ORDER BY e.evidence_score DESC, e.target_id LIMIT {top_k}""",
        [gene_id] + _broad,
    ).df()

    drugs = con.execute(
        _DRUG_QUERY.format(score_col="evidence_score", limit=40),
        [gene_id, gene_id],
    ).df()
    drugs = drugs.drop_duplicates(subset=["drug_name"], keep="first").reset_index(drop=True)

    _LOG = lambda s: math.log(max(s, 1e-6))

    chains: list[dict] = []

    # ── Primary path: true graph traversal ───────────────────────────────────
    # Use only when both derived edge types are present in the KG.
    if not pathways.empty and not diseases.empty and not drugs.empty:
        pw_ids  = pathways["pathway_id"].tolist()
        dis_ids = diseases["disease_id"].tolist()

        ph_placeholders  = ",".join(["?"] * len(pw_ids))
        dis_placeholders = ",".join(["?"] * len(dis_ids))

        # pathway -[implicated_in]-> disease
        pw_dis = con.execute(
            f"""SELECT source_id AS pathway_id, target_id AS disease_id, evidence_score
                FROM edges
                WHERE edge_type = 'implicated_in'
                  AND source_id IN ({ph_placeholders})
                  AND target_id IN ({dis_placeholders})""",
            pw_ids + dis_ids,
        ).df()

        # drug -[indicated_for]-> disease
        drug_ids = drugs["drug_id"].tolist()
        if drug_ids:
            dr_placeholders = ",".join(["?"] * len(drug_ids))
            drug_dis = con.execute(
                f"""SELECT source_id AS drug_id, target_id AS disease_id, evidence_score
                    FROM edges
                    WHERE edge_type = 'indicated_for'
                      AND source_id IN ({dr_placeholders})
                      AND target_id IN ({dis_placeholders})""",
                drug_ids + dis_ids,
            ).df()
        else:
            drug_dis = pw_dis.iloc[0:0]  # empty

        # Build true chains: gene→pathway, pathway→disease, drug→disease (same disease)
        if not pw_dis.empty and not drug_dis.empty:
            pw_map   = pathways.set_index("pathway_id")[["pathway_name", "evidence_score"]].to_dict("index")
            dis_map  = diseases.set_index("disease_id")[["disease_name", "evidence_score"]].to_dict("index")
            drug_map = drugs.set_index("drug_id")[["drug_name", "evidence_score", "moa", "phase",
                                                   "n_sources"]].to_dict("index")

            for _, pd_row in pw_dis.iterrows():
                pw_id  = pd_row["pathway_id"]
                dis_id = pd_row["disease_id"]
                dis_info = dis_map.get(dis_id, {})
                pw_info  = pw_map.get(pw_id, {})

                matching_drugs = drug_dis[drug_dis["disease_id"] == dis_id]
                for _, dd_row in matching_drugs.iterrows():
                    dr_id   = dd_row["drug_id"]
                    dr_info = drug_map.get(dr_id, {})
                    dr_phase = str(dr_info.get("phase") or "")
                    dr_score = _PHASE_SCORE.get(dr_phase.upper(), float(dr_info.get("evidence_score", 0.3)))
                    chain_score = (
                        _LOG(float(pw_info.get("evidence_score", 0.5)))
                        + _LOG(float(pd_row["evidence_score"]))       # pathway→disease link
                        + _LOG(float(dd_row["evidence_score"]))       # drug→disease link
                        + _LOG(dr_score)
                    )
                    chains.append({
                        "gene":           gene_id,
                        "pathway":        pw_info.get("pathway_name", pw_id),
                        "pathway_id":     pw_id,
                        "disease":        dis_info.get("disease_name", dis_id),
                        "disease_id":     dis_id,
                        "drug":           dr_info.get("drug_name", dr_id),
                        "drug_moa":       str(dr_info.get("moa") or ""),
                        "phase":          dr_phase,
                        "chain_score":    chain_score,
                        "n_sources":      int(dr_info.get("n_sources", 1)),
                        "evidence_type":  "traversal",
                    })

    # ── Fallback: cross-join when traversal yields nothing ────────────────────
    if not chains and not pathways.empty and not diseases.empty and not drugs.empty:
        for _, p in pathways.head(top_k).iterrows():
            for _, d in diseases.head(top_k).iterrows():
                for _, dr in drugs.head(top_k).iterrows():
                    dr_score = _PHASE_SCORE.get(str(dr["phase"]).upper(),
                                                float(dr["evidence_score"]))
                    chain_score = (_LOG(p["evidence_score"])
                                   + _LOG(d["evidence_score"])
                                   + _LOG(dr_score))
                    chains.append({
                        "gene":          gene_id,
                        "pathway":       p["pathway_name"],
                        "pathway_id":    p["pathway_id"],
                        "disease":       d["disease_name"],
                        "disease_id":    d["disease_id"],
                        "drug":          dr["drug_name"],
                        "drug_moa":      str(dr["moa"] or ""),
                        "phase":         str(dr["phase"] or ""),
                        "chain_score":   chain_score,
                        "n_sources":     int(dr["n_sources"]),
                        "evidence_type": "inferred",
                    })

    con.close()

    # One chain per (disease, drug), through its best pathway.
    # Without this the same drug fills every per-disease slot once per pathway.
    # Best = highest chain score; ties (common — Reactome edges all score 1.0 and
    # pathway→disease often inherits the gene's own disease score) go to the
    # pathway ranked higher by _PATHWAY_QUERY, i.e. the more specific one.
    # The other pathways that reach the same disease are kept in other_pathways.
    pw_rank = {pid: i for i, pid in enumerate(pathways["pathway_id"])}
    best: dict[tuple, dict] = {}
    for ch in sorted(chains, key=lambda x: (-x["chain_score"],
                                            pw_rank.get(x["pathway_id"], len(pw_rank)))):
        key = (ch["disease_id"], ch["drug"])
        if key in best:
            best[key]["other_pathways"].append(ch["pathway"])
        else:
            best[key] = {**ch, "other_pathways": []}

    # Disease diversity cap: at most _max_per_disease distinct drugs per disease.
    seen_disease: dict[str, int] = {}
    diverse: list[dict] = []
    # Tie-breaks for equal scores: drugs backed by more independent databases
    # first (#15; was alphabetical), then name and IDs so the order is stable.
    for ch in sorted(best.values(), key=lambda x: (-x["chain_score"], x["disease_id"],
                                                   -x["n_sources"], x["drug"],
                                                   x["pathway_id"])):
        cnt = seen_disease.get(ch["disease"], 0)
        if cnt < _max_per_disease:
            diverse.append(ch)
            seen_disease[ch["disease"]] = cnt + 1
        if len(diverse) >= max_chains:
            break
    return diverse


def compute_top_stats(gene_id: str) -> dict:
    """
    Returns:
    {
      disease_count, drug_count, pathway_count,
      top_pathways:  [{pathway_id, pathway_name, score}],
      top_diseases:  [{disease_id, disease_name, score}],
      top_drugs:     [{drug_id, drug_name, moa, phase, score}],
    }
    """
    if not kg_available():
        return {}

    con = _con()

    diseases = con.execute(
        """SELECT e.target_id AS disease_id, n.name AS disease_name, e.evidence_score AS score
           FROM edges e JOIN nodes n ON e.target_id = n.node_id
           WHERE e.source_id = ? AND e.edge_type = 'associated_with'
           ORDER BY e.evidence_score DESC, e.target_id LIMIT 10""",
        [gene_id],
    ).df()

    pathways = con.execute(
        _PATHWAY_QUERY.format(score_col="score", limit=10),
        [gene_id],
    ).df()

    # Same pool and ordering as extract_chains; the same drug can arrive from
    # several databases, so keep its best-ranked row only.
    drugs = (con.execute(_DRUG_QUERY.format(score_col="score", limit=40), [gene_id, gene_id])
                .df()
                .drop_duplicates(subset=["drug_id"], keep="first")
                .head(10)
                .reset_index(drop=True))

    # Distinct counts: a drug reported by both Open Targets and DGIdb is one drug.
    counts = con.execute(
        """SELECT
            count(DISTINCT CASE WHEN source_id = ? AND edge_type = 'associated_with'
                                THEN target_id END)                              AS dc,
            count(DISTINCT CASE WHEN target_id = ? AND source_type = 'drug'
                                 AND edge_type IN ('targets','inhibits','activates','modulates')
                                THEN source_id END)                              AS drug_c,
            count(DISTINCT CASE WHEN source_id = ? AND edge_type = 'participates_in'
                                THEN target_id END)                              AS pc
           FROM edges
           WHERE source_id = ? OR target_id = ?""",
        [gene_id] * 5,
    ).fetchone()
    con.close()

    return {
        "disease_count": int(counts[0]),
        "drug_count":    int(counts[1]),
        "pathway_count": int(counts[2]),
        "top_diseases":  diseases.to_dict(orient="records"),
        "top_pathways":  pathways.to_dict(orient="records"),
        "top_drugs":     drugs.to_dict(orient="records"),
    }
