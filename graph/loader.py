"""
Graph query layer — loads subgraphs from DuckDB into NetworkX for traversal.

Uses:
  Tier A: DuckDB SQL for filtering / ranking across full edge set
  Tier B: NetworkX for subgraph construction and path analysis
"""
import os, json
import duckdb
import networkx as nx
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from graph.schema import NODE_COLORS, NODE_GENE

DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
EDGES_PQ = os.path.join(DATA_DIR, "edges.parquet")
NODES_PQ = os.path.join(DATA_DIR, "nodes.parquet")


def get_connection(read_only=True) -> duckdb.DuckDBPyConnection:
    """In-memory DuckDB with `edges` / `nodes` views over the Parquet files beside this code.

    The views are rebuilt on every connect from paths derived from this file's location, so moving
    or cloning the repo can't break them. gene_agent.db is deliberately not used: it only held the
    same two views, saved with the absolute paths from build time.
    `read_only` is kept for backward compatibility; the views are read-only anyway.
    """
    con = duckdb.connect()
    if os.path.exists(EDGES_PQ):
        con.execute(f"CREATE VIEW edges AS SELECT * FROM '{EDGES_PQ}'")
    if os.path.exists(NODES_PQ):
        con.execute(f"CREATE VIEW nodes AS SELECT * FROM '{NODES_PQ}'")
    return con


_con = get_connection  # backward-compat alias used by chains.py and extend_kg.py

def kg_available() -> bool:
    return os.path.exists(EDGES_PQ) and os.path.exists(NODES_PQ)


def load_subgraph(
    gene_id: str,
    max_hops: int = 2,
    min_evidence: float = 0.3,
    max_nodes: int = 80,
) -> nx.DiGraph:
    """
    Pull all edges within max_hops of gene_id and build a NetworkX DiGraph.
    Applies min_evidence threshold at hop 2 to keep the graph manageable.
    Returns empty graph if gene not found.
    """
    if not kg_available():
        return nx.DiGraph()

    con = _con()

    # Hop 1 — all direct edges (no threshold)
    hop1 = con.execute(
        """SELECT source_id, source_type, edge_type, target_id, target_type, evidence_score
           FROM edges
           WHERE source_id = ? OR target_id = ?""",
        [gene_id, gene_id],
    ).df()

    if hop1.empty:
        con.close()
        return nx.DiGraph()

    neighbor_ids = list(set(hop1["source_id"].tolist()) | set(hop1["target_id"].tolist()))

    # Hop 2 — expand ONLY through gene-type neighbours (the mechanistic
    # neighbourhood). Disease/pathway nodes are genome-wide hubs connected to
    # thousands of genes; expanding through them explodes the query and the
    # result is trimmed to max_nodes anyway. A hard LIMIT bounds the worst case.
    gene_neighbors = sorted(
        set(hop1.loc[hop1["source_type"] == "gene", "source_id"]) |
        set(hop1.loc[hop1["target_type"] == "gene", "target_id"])
    )
    if max_hops >= 2 and 0 < len(gene_neighbors) < 200:
        placeholders = ",".join(["?"] * len(gene_neighbors))
        hop2 = con.execute(
            f"""SELECT source_id, source_type, edge_type, target_id, target_type, evidence_score
                FROM edges
                WHERE (source_id IN ({placeholders}) OR target_id IN ({placeholders}))
                  AND evidence_score >= ?
                ORDER BY evidence_score DESC
                LIMIT 3000""",
            gene_neighbors + gene_neighbors + [min_evidence],
        ).df()
    else:
        hop2 = hop1.iloc[0:0]

    # Load node metadata
    all_ids = list(set(neighbor_ids))
    if max_hops >= 2:
        all_ids = list(set(all_ids +
                           hop2["source_id"].tolist() +
                           hop2["target_id"].tolist()))

    placeholders = ",".join(["?"] * len(all_ids))
    # A node_id can rarely appear under >1 node_type (e.g. "thyroid" is both a
    # tissue and a drug). Drop duplicates so the node_id index stays unique.
    node_meta = (
        con.execute(
            f"SELECT node_id, node_type, name FROM nodes WHERE node_id IN ({placeholders})",
            all_ids,
        )
        .df()
        .drop_duplicates(subset="node_id", keep="first")
        .set_index("node_id")
        .to_dict(orient="index")
    )
    con.close()

    import pandas as pd
    all_edges_df = pd.concat([hop1, hop2]).drop_duplicates(
        subset=["source_id", "edge_type", "target_id"]
    )

    G = nx.DiGraph()
    # Add gene node first so it's always present
    meta = node_meta.get(gene_id, {"node_type": NODE_GENE, "name": gene_id})
    G.add_node(gene_id,
               node_type=meta.get("node_type", NODE_GENE),
               name=meta.get("name", gene_id),
               color=NODE_COLORS.get(meta.get("node_type", NODE_GENE), "#888888"))

    for _, row in all_edges_df.iterrows():
        for nid in (row["source_id"], row["target_id"]):
            if nid not in G:
                m = node_meta.get(nid, {})
                ntype = m.get("node_type", "gene")
                G.add_node(nid,
                           node_type=ntype,
                           name=m.get("name", nid),
                           color=NODE_COLORS.get(ntype, "#888888"))
        G.add_edge(row["source_id"], row["target_id"],
                   edge_type=row["edge_type"],
                   weight=float(row["evidence_score"]))

    # Trim to max_nodes by keeping highest-degree nodes and the query gene
    if G.number_of_nodes() > max_nodes:
        degree_sorted = sorted(G.degree(), key=lambda x: x[1], reverse=True)
        keep = {gene_id} | {n for n, _ in degree_sorted[:max_nodes - 1]}
        G = G.subgraph(keep).copy()

    return G


def top_pathways(G: nx.DiGraph, k: int = 5) -> list[str]:
    """Return top k pathway node_ids by degree centrality."""
    pathway_nodes = [n for n in G.nodes if G.nodes[n].get("node_type") == "pathway"]
    if not pathway_nodes:
        return []
    centrality = nx.degree_centrality(G)
    return sorted(pathway_nodes, key=lambda n: centrality.get(n, 0), reverse=True)[:k]


def gene_stats(gene_id: str) -> dict:
    """Return summary counts for a gene from the KG."""
    if not kg_available():
        return {}
    con = _con()
    # Count distinct entities, not edges: the same drug can come from several
    # databases, and OmniPath gene→gene edges reuse the drug edge types.
    row = con.execute(
        """SELECT
            count(DISTINCT CASE WHEN source_id = ? AND edge_type = 'associated_with'
                                THEN target_id END)                   AS disease_count,
            count(DISTINCT CASE WHEN target_id = ? AND source_type = 'drug'
                                 AND edge_type IN ('targets','inhibits','activates','modulates')
                                THEN source_id END)                   AS drug_count,
            count(DISTINCT CASE WHEN source_id = ? AND edge_type = 'participates_in'
                                THEN target_id END)                   AS pathway_count,
            count(DISTINCT CASE WHEN source_id = ? AND edge_type = 'expressed_in'
                                THEN target_id END)                   AS tissue_count
           FROM edges
           WHERE source_id = ? OR target_id = ?""",
        [gene_id] * 6,
    ).fetchone()
    con.close()
    if row:
        return {"disease_count": row[0], "drug_count": row[1],
                "pathway_count": row[2], "tissue_count": row[3]}
    return {}
