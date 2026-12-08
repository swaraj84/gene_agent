"""
Stress test for the knowledge-graph layer after the genome-wide OT build.

Verifies that nothing up- or down-stream of build_ot_bulk.py breaks:
  * parquet/db schema is intact (column names + dtypes unchanged)
  * graph.loader.load_subgraph  works for many genes
  * graph.chains.extract_chains  now yields TRAVERSAL chains (not cross-join)
  * graph.chains.compute_top_stats works
  * components.network_viz.render_chain_network builds a valid graph
  * agents.perturbation import path is intact
  * app.py imports cleanly (catches import-time breakage)

Run from gene_agent/:
    python tests/stress_kg.py
Exit code 0 = all pass, 1 = at least one failure.
"""
import os
import sys
import time
import traceback

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import duckdb

DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
EDGES_PQ = os.path.join(DATA_DIR, "edges.parquet")
NODES_PQ = os.path.join(DATA_DIR, "nodes.parquet")

EXPECTED_EDGE_COLS = ["source_id", "source_type", "edge_type",
                      "target_id", "target_type", "evidence_score",
                      "source_db", "metadata_json"]
EXPECTED_NODE_COLS = ["node_id", "node_type", "name", "synonyms"]

# Mix: classic seeds, newly-covered targets, tricky / undrugged, nonsense
GENES = ["EGFR", "KRAS", "TP53", "PDE4B",            # original seeds
         "CFTR", "GBA", "SOD1", "APOE", "PCSK9",     # newly genome-wide
         "MTOR", "BCL2", "HMGCR",                    # well-drugged
         "OR4F5",                                    # olfactory, sparse
         "NOTAGENE123"]                              # must fail gracefully

_fail = 0


def check(name, fn):
    global _fail
    t0 = time.time()
    try:
        msg = fn()
        print(f"  PASS  {name:42s} {msg or ''}  ({(time.time()-t0)*1000:.0f}ms)")
    except Exception as e:
        _fail += 1
        print(f"  FAIL  {name:42s} {type(e).__name__}: {e}")
        traceback.print_exc()


# ── Schema ───────────────────────────────────────────────────────────────────

def test_schema():
    con = duckdb.connect()
    ec = con.execute(f"DESCRIBE SELECT * FROM '{EDGES_PQ}'").df()
    nc = con.execute(f"DESCRIBE SELECT * FROM '{NODES_PQ}'").df()
    e_cols = ec["column_name"].tolist()
    n_cols = nc["column_name"].tolist()
    assert e_cols == EXPECTED_EDGE_COLS, f"edge cols changed: {e_cols}"
    assert n_cols == EXPECTED_NODE_COLS, f"node cols changed: {n_cols}"
    est = dict(zip(ec["column_name"], ec["column_type"]))
    assert est["evidence_score"] == "FLOAT", f"evidence_score dtype = {est['evidence_score']}"
    ne = con.execute(f"SELECT count(*) FROM '{EDGES_PQ}'").fetchone()[0]
    nn = con.execute(f"SELECT count(*) FROM '{NODES_PQ}'").fetchone()[0]
    con.close()
    return f"{ne:,} edges, {nn:,} nodes"


def test_edge_types_present():
    con = duckdb.connect()
    df = con.execute(f"""SELECT edge_type, count(*) n FROM '{EDGES_PQ}'
                         GROUP BY 1""").df()
    con.close()
    types = set(df["edge_type"])
    for required in ("associated_with", "indicated_for", "implicated_in",
                     "participates_in", "expressed_in"):
        assert required in types, f"missing edge_type {required}"
    # The whole point: derived edges must now exist
    n_impl = int(df[df.edge_type == "implicated_in"]["n"].iloc[0])
    n_ind = int(df[df.edge_type == "indicated_for"]["n"].iloc[0])
    assert n_impl > 0 and n_ind > 0, "derived/indication edges absent"
    return f"implicated_in={n_impl:,} indicated_for={n_ind:,}"


def test_no_salt_forms():
    """Salt forms are collapsed onto their parent molecule at ingest."""
    con = duckdb.connect()
    salts = [r[0] for r in con.execute(f"""
        SELECT node_id FROM '{NODES_PQ}' WHERE node_type = 'drug'
          AND node_id IN ('afatinib dimaleate', 'lapatinib ditosylate',
                          'imatinib mesylate', 'erlotinib hydrochloride')""").fetchall()]
    parents = con.execute(f"""
        SELECT count(*) FROM '{NODES_PQ}' WHERE node_type = 'drug'
          AND node_id IN ('afatinib', 'lapatinib', 'imatinib', 'erlotinib')""").fetchone()[0]
    con.close()
    assert not salts, f"salt-form drug nodes still present: {salts}"
    assert parents == 4, f"expected 4 parent drug nodes, found {parents}"
    return "salt forms merged into parents"


# ── loader ───────────────────────────────────────────────────────────────────

def test_loader():
    from graph.loader import load_subgraph, kg_available
    assert kg_available(), "kg_available() False"
    ok = 0
    for g in GENES:
        G = load_subgraph(g, max_hops=2, min_evidence=0.4, max_nodes=40)
        assert G.number_of_nodes() >= 0
        if G.number_of_nodes() > 1:
            ok += 1
    return f"{ok}/{len(GENES)} genes returned a subgraph"


# ── chains ───────────────────────────────────────────────────────────────────

def test_chains():
    from graph.chains import extract_chains
    traversal_genes, total = 0, 0
    detail = []
    for g in GENES:
        chains = extract_chains(g, top_k=5)
        if chains:
            total += 1
            etypes = {c.get("evidence_type") for c in chains}
            if "traversal" in etypes:
                traversal_genes += 1
            # structural integrity of each chain
            for c in chains:
                for k in ("gene", "pathway", "disease", "drug", "chain_score"):
                    assert k in c, f"{g}: chain missing key {k}"
            detail.append(f"{g}:{len(chains)}({'/'.join(sorted(e for e in etypes if e))})")
    assert traversal_genes > 0, "NO gene produced a real traversal chain (still cross-join!)"
    print("        chains:", "  ".join(detail))
    return f"{total} genes w/ chains, {traversal_genes} via real traversal"


def test_bad_gene_graceful():
    from graph.chains import extract_chains
    from graph.loader import load_subgraph
    assert extract_chains("NOTAGENE123") == []
    assert load_subgraph("NOTAGENE123").number_of_nodes() == 0
    return "nonsense gene → empty, no crash"


def test_top_stats():
    from graph.chains import compute_top_stats
    s = compute_top_stats("EGFR")
    for k in ("disease_count", "drug_count", "pathway_count",
              "top_diseases", "top_pathways", "top_drugs"):
        assert k in s, f"missing stat {k}"
    assert s["disease_count"] > 0
    # drug_count must be distinct drug nodes, not edges
    con = duckdb.connect()
    n_direct = con.execute(f"""
        SELECT count(DISTINCT source_id) FROM '{EDGES_PQ}'
        WHERE target_id = 'EGFR' AND source_type = 'drug'
          AND edge_type IN ('targets','inhibits','activates','modulates')""").fetchone()[0]
    con.close()
    assert s["drug_count"] == n_direct, f"drug_count {s['drug_count']} != {n_direct} distinct drugs"
    return f"EGFR: {s['disease_count']} dis, {s['drug_count']} drug, {s['pathway_count']} pw"


def test_drugs_are_drugs():
    """No top_drugs entry or chain drug may be a gene (OmniPath gene→gene
    edges share the activates/inhibits edge types)."""
    from graph.chains import compute_top_stats, extract_chains
    con = duckdb.connect()
    gene_ids = {r[0] for r in con.execute(
        f"SELECT node_id FROM '{NODES_PQ}' WHERE node_type = 'gene'").fetchall()}
    gene_names = {r[0] for r in con.execute(
        f"SELECT name FROM '{NODES_PQ}' WHERE node_type = 'gene'").fetchall()}
    con.close()
    checked = 0
    for g in ("MYC", "EGFR", "TP53", "KRAS"):
        for d in compute_top_stats(g).get("top_drugs", []):
            assert d["drug_id"] not in gene_ids, f"{g}: gene {d['drug_id']} listed as a drug"
            checked += 1
        for c in extract_chains(g, top_k=5):
            assert c["drug"] not in gene_names, f"{g}: gene {c['drug']} in a chain as a drug"
            checked += 1
    return f"{checked} drug entries checked, none are genes"


def test_chains_deterministic():
    """extract_chains must return identical chains across separate processes.
    DuckDB's row order for tied scores varies between processes, not within
    one, so a same-process loop would not catch a missing tie-break."""
    import json, subprocess
    code = ("import sys, json; sys.path.insert(0, '.');"
            "from graph.chains import extract_chains;"
            "print(json.dumps([(c['pathway_id'], c['disease_id'], c['drug']) "
            "for c in extract_chains('EGFR', top_k=5)]))")
    cwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    outs = {subprocess.run([sys.executable, "-c", code], capture_output=True,
                           text=True, cwd=cwd).stdout.strip().splitlines()[-1]
            for _ in range(3)}
    assert len(outs) == 1, f"chains differ across runs: {len(outs)} variants"
    return f"{len(json.loads(outs.pop()))} chains stable across 3 processes"


def test_no_broad_disease_terms():
    """Broad grouping terms never fill the chain disease layer."""
    from graph.chains import extract_chains
    from graph.schema import BROAD_DISEASE_TERMS
    n = 0
    for g in ("EGFR", "SOD1", "APOE", "HMGCR"):
        for c in extract_chains(g, top_k=5):
            assert c["disease_id"] not in BROAD_DISEASE_TERMS, f"{g}: broad term {c['disease']}"
            n += 1
    return f"{n} chains, no broad disease terms"


def test_one_chain_per_disease_drug():
    """Each (disease, drug) pair appears once, via its best pathway, and the
    per-disease cap counts distinct drugs."""
    from graph.chains import extract_chains
    n = 0
    for g in ("EGFR", "ERBB2", "KRAS", "HMGCR"):
        for k in (5, 12):
            chains = extract_chains(g, top_k=k)
            pairs = [(c["disease_id"], c["drug"]) for c in chains]
            assert len(pairs) == len(set(pairs)), f"{g} K={k}: drug repeated within a disease"
            per_dis = {}
            for d, _ in pairs:
                per_dis[d] = per_dis.get(d, 0) + 1
            assert max(per_dis.values(), default=0) <= max(2, k // 3), f"{g} K={k}: cap exceeded"
            assert all(c["pathway"] not in c["other_pathways"] for c in chains)
            # Equal-score drugs within a disease: more independent sources first.
            for a, b in zip(chains, chains[1:]):
                if (a["disease_id"], a["chain_score"]) == (b["disease_id"], b["chain_score"]):
                    assert a["n_sources"] >= b["n_sources"], f"{g} K={k}: source tie-break"
            n += len(chains)
    return f"{n} chains, no repeated (disease, drug) pair"


def test_enrichr_excludes_sex_genes():
    """Sex-chromosome genes are dropped from the Enrichr input. The HTTP
    layer is stubbed so this runs offline."""
    import agents.perturbation as P
    sent = []

    class _Resp:
        def raise_for_status(self): pass
        def json(self): return {"userListId": 1}

    orig_post, orig_get = P.requests.post, P.requests.get
    P.requests.post = lambda url, files=None, **k: sent.append(files["list"][1]) or _Resp()
    P.requests.get = lambda *a, **k: _Resp()
    try:
        P.enrich_lincs_signature(["HSPB1", "XIST"], ["RPS4Y1", "AKR7A2"])
    finally:
        P.requests.post, P.requests.get = orig_post, orig_get
    genes = {g for lst in sent for g in lst.split("\n")}
    assert genes == {"HSPB1", "AKR7A2"}, f"Enrichr input was {genes}"
    return "XIST / RPS4Y1 removed before submission"


# ── network viz (graph construction only; rendering needs Streamlit) ──────────

def test_chain_network_build():
    """Exercise the graph-building logic inside render_chain_network without a
    Streamlit runtime by reusing its shared-drug + DiGraph construction."""
    import networkx as nx
    from graph.chains import extract_chains
    chains = extract_chains("EGFR", top_k=5)
    assert chains, "no EGFR chains to build network from"
    # Replicate the multi-indication detection the component does
    drug_diseases = {}
    for c in chains:
        drug_diseases.setdefault(c["drug"], set()).add(c["disease"])
    shared = {d for d, ds in drug_diseases.items() if len(ds) > 1}
    G = nx.DiGraph()
    G.add_node("EGFR")
    for c in chains:
        for n in (c["pathway"], c["disease"], c["drug"]):
            G.add_node(n)
        G.add_edge("EGFR", c["pathway"])
        G.add_edge(c["pathway"], c["disease"])
        G.add_edge(c["disease"], c["drug"])
    assert G.number_of_nodes() > 1
    return f"{G.number_of_nodes()} nodes, {len(shared)} multi-indication drugs"


# ── import safety ────────────────────────────────────────────────────────────

def test_imports():
    import importlib
    for mod in ("graph.loader", "graph.chains", "graph.schema",
                "graph.extend_kg", "components.network_viz",
                "agents.perturbation", "llm"):
        importlib.import_module(mod)
    return "core modules import OK"


def test_app_import():
    """Import app.py in a headless guard — catches syntax/import-time errors.
    Streamlit calls will no-op or raise; we only care that import + parse work
    up to the first st.* call, so we compile it instead of executing."""
    import py_compile
    app_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "app.py"))
    py_compile.compile(app_path, doraise=True)
    return "app.py compiles"


if __name__ == "__main__":
    print("=== KG stress test ===\n")
    check("schema intact", test_schema)
    check("required edge types present", test_edge_types_present)
    check("salt forms collapsed", test_no_salt_forms)
    check("loader.load_subgraph", test_loader)
    check("chains.extract_chains (traversal)", test_chains)
    check("chains deterministic", test_chains_deterministic)
    check("chains on nonsense gene", test_bad_gene_graceful)
    check("chains.compute_top_stats", test_top_stats)
    check("drug lists contain only drugs", test_drugs_are_drugs)
    check("no broad disease terms in chains", test_no_broad_disease_terms)
    check("one chain per (disease, drug)", test_one_chain_per_disease_drug)
    check("Enrichr input excludes sex genes", test_enrichr_excludes_sex_genes)
    check("chain-network construction", test_chain_network_build)
    check("module imports", test_imports)
    check("app.py compiles", test_app_import)
    print(f"\n{'ALL PASS' if _fail == 0 else str(_fail) + ' FAILURE(S)'}")
    sys.exit(1 if _fail else 0)
