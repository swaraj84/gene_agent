"""
On-demand KG extension — adds Open Targets disease/drug/pathway edges
for any gene not already present in the knowledge graph.
Appends to data/edges.parquet and data/nodes.parquet; DuckDB views
pick up the new data automatically on the next query.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
from graph.loader import _con

_DATA_DIR  = os.path.join(os.path.dirname(os.path.dirname(__file__)), "data")
_EDGES_PQ  = os.path.join(_DATA_DIR, "edges.parquet")
_NODES_PQ  = os.path.join(_DATA_DIR, "nodes.parquet")


def _has_ot_disease_edges(gene: str) -> bool:
    """True if the gene already has Open Targets associated_with edges."""
    try:
        con = _con()
        n = con.execute(
            """SELECT count(*) FROM edges
               WHERE source_id = ?
                 AND edge_type  = 'associated_with'
                 AND source_db  = 'open_targets'""",
            [gene.upper()],
        ).fetchone()[0]
        con.close()
        return n > 0
    except Exception:
        return False


def ensure_gene_in_kg(gene_symbol: str) -> bool:
    """
    Fetches Open Targets disease/drug/pathway edges for gene_symbol and
    appends them to the KG parquets if not already present.

    Returns True if new data was added, False if already present or fetch failed.
    """
    gene = gene_symbol.upper()
    if _has_ot_disease_edges(gene):
        return False

    # Import ingest function from ingestion/build_graph.py
    ingestion_dir = os.path.join(os.path.dirname(os.path.dirname(__file__)), "ingestion")
    root_dir      = os.path.dirname(os.path.dirname(__file__))
    for d in (root_dir, ingestion_dir):
        if d not in sys.path:
            sys.path.insert(0, d)

    try:
        from build_graph import ingest_open_targets  # type: ignore
    except ImportError as e:
        print(f"[extend_kg] Cannot import ingest_open_targets: {e}")
        return False

    print(f"[extend_kg] Fetching Open Targets data for {gene} on demand…")
    new_edges, new_nodes = ingest_open_targets([gene_symbol])
    if not new_edges:
        print(f"[extend_kg] No Open Targets data returned for {gene}")
        return False

    # Derive pathway→disease edges for the new gene too
    from ingestion.build_graph import derive_pathway_disease_edges  # type: ignore
    new_edges.extend(derive_pathway_disease_edges(new_edges))

    try:
        import polars as pl

        existing_edges = pl.read_parquet(_EDGES_PQ)
        existing_nodes = pl.read_parquet(_NODES_PQ)

        new_edges_df = pl.DataFrame(new_edges)
        new_nodes_df = pl.DataFrame(new_nodes)

        # Align columns and dtypes to match existing schema
        for col in existing_edges.columns:
            if col not in new_edges_df.columns:
                new_edges_df = new_edges_df.with_columns(
                    pl.lit(None).cast(existing_edges[col].dtype).alias(col)
                )
            elif new_edges_df[col].dtype != existing_edges[col].dtype:
                new_edges_df = new_edges_df.with_columns(
                    pl.col(col).cast(existing_edges[col].dtype)
                )
        for col in existing_nodes.columns:
            if col not in new_nodes_df.columns:
                new_nodes_df = new_nodes_df.with_columns(
                    pl.lit(None).cast(existing_nodes[col].dtype).alias(col)
                )
            elif new_nodes_df[col].dtype != existing_nodes[col].dtype:
                new_nodes_df = new_nodes_df.with_columns(
                    pl.col(col).cast(existing_nodes[col].dtype)
                )

        merged_edges = pl.concat(
            [existing_edges, new_edges_df.select(existing_edges.columns)]
        ).unique(subset=["source_id", "edge_type", "target_id", "source_db"])

        merged_nodes = pl.concat(
            [existing_nodes, new_nodes_df.select(existing_nodes.columns)]
        ).unique(subset=["node_id", "node_type"])

        merged_edges.write_parquet(_EDGES_PQ)
        merged_nodes.write_parquet(_NODES_PQ)

        print(
            f"[extend_kg] Added {len(new_edges)} edges for {gene}. "
            f"KG now has {len(merged_edges):,} edges."
        )
        return True
    except Exception as e:
        print(f"[extend_kg] Parquet update failed: {e}")
        return False
