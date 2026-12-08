"""Reactome pathway membership from local parquet (queried with DuckDB)."""
import os
import duckdb
import sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import config


def fetch(entrez_id: str) -> list[dict]:
    """
    Returns: [{"reactome_id", "pathway_name"}, ...]
    Requires data/reactome.parquet (see setup/download_data.sh).
    Returns [] if the parquet is missing rather than crashing.
    """
    parquet = config.PARQUET["reactome"]
    if not os.path.exists(parquet):
        print(f"[pathway] WARNING: {parquet} not found — run setup/download_data.sh first")
        return []

    try:
        con = duckdb.connect()
        df = con.execute(
            f"SELECT DISTINCT reactome_id, pathway_name FROM '{parquet}' WHERE entrez_id = ?",
            [entrez_id],
        ).df()
        return df.to_dict(orient="records")
    except Exception as e:
        print(f"[pathway] fetch failed: {e}")
        return []
