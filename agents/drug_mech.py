"""Drug mechanism data from ChEMBL REST API and local DGIdb parquet."""
import os
import requests
import duckdb
import sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import config

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"


# ── ChEMBL helpers ─────────────────────────────────────────────────────────────

def _chembl_target_id(gene_symbol: str) -> str | None:
    """Resolve gene symbol → ChEMBL target ID (SINGLE PROTEIN)."""
    try:
        resp = requests.get(
            f"{CHEMBL_BASE}/target.json",
            params={"gene_name": gene_symbol, "target_type": "SINGLE PROTEIN"},
            timeout=15,
        )
        resp.raise_for_status()
        targets = resp.json().get("targets", [])
        return targets[0]["target_chembl_id"] if targets else None
    except Exception as e:
        print(f"[drug_mech] ChEMBL target lookup failed: {e}")
        return None


def _chembl_mechanisms(target_id: str) -> list[dict]:
    try:
        resp = requests.get(
            f"{CHEMBL_BASE}/mechanism.json",
            params={"target_chembl_id": target_id, "limit": 20},
            timeout=15,
        )
        resp.raise_for_status()
        rows = []
        for m in resp.json().get("mechanisms", []):
            rows.append({
                "drug":          m.get("molecule_name", ""),
                "moa":           m.get("mechanism_of_action", ""),
                "action_type":   m.get("action_type", ""),
                "chembl_drug_id": m.get("molecule_chembl_id", ""),
                "source":        "chembl",
            })
        return rows
    except Exception as e:
        print(f"[drug_mech] ChEMBL mechanism fetch failed: {e}")
        return []


# ── DGIdb helper ───────────────────────────────────────────────────────────────

def _dgidb_interactions(gene_symbol: str) -> list[dict]:
    parquet = config.PARQUET["dgidb"]
    if not os.path.exists(parquet):
        print(f"[drug_mech] WARNING: {parquet} not found — run setup/download_data.sh first")
        return []
    try:
        con = duckdb.connect()
        # DGIdb interactions.tsv columns: gene_name, drug_name, interaction_types, ...
        # DGIdb column: interaction_type (singular), approved, anti_neoplastic
        df = con.execute(
            f"""SELECT drug_name, interaction_type, approved, anti_neoplastic
                FROM '{parquet}' WHERE gene_name = ?
                AND drug_name IS NOT NULL AND drug_name != ''
                LIMIT 30""",
            [gene_symbol],
        ).df()
        return [
            {
                "drug":             row["drug_name"],
                "interaction_type": row.get("interaction_type", ""),
                "approved":         row.get("approved", ""),
                "source":           "dgidb",
            }
            for _, row in df.iterrows()
        ]
    except Exception as e:
        print(f"[drug_mech] DGIdb fetch failed: {e}")
        return []


# ── Public interface ───────────────────────────────────────────────────────────

def fetch(gene_symbol: str) -> list[dict]:
    """
    Returns combined drug mechanism rows from ChEMBL and DGIdb.
    Each row: {"drug", "moa"/"interaction_type", "source", ...}
    """
    results: list[dict] = []

    target_id = _chembl_target_id(gene_symbol)
    if target_id:
        results.extend(_chembl_mechanisms(target_id))

    results.extend(_dgidb_interactions(gene_symbol))
    return results
