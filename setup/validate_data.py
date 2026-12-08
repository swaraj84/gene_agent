"""
Phase 1 validation — checks that all parquet files exist and have sensible row counts.
Run from gene_agent/: python setup/validate_data.py
"""
import os
import sys

SCRIPT_DIR = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(SCRIPT_DIR, ".."))
import config

try:
    import duckdb
except ImportError:
    sys.exit("ERROR: duckdb not installed. Run: conda install -c conda-forge duckdb")

EXPECTED_MINIMUMS = {
    "dgidb":     50_000,
    "reactome":  100_000,   # human-only filter → ~156k rows
    "hpa":       500_000,   # optional: skip if not downloaded
    "gtex":      50_000,
    "panglaodb": 8_000,     # optional: skip if not downloaded
}
OPTIONAL = {"hpa", "panglaodb"}

EGFR_ENTREZ = "1956"
EGFR_ENSEMBL = "ENSG00000146648"

print("── Parquet file validation ──────────────────────────────")
all_ok = True

for key, path in config.PARQUET.items():
    optional = key in OPTIONAL
    if not os.path.exists(path):
        tag = "SKIP " if optional else "MISSING"
        print(f"  {tag}  {key:12s} → {path}{'  (optional)' if optional else ''}")
        if not optional:
            all_ok = False
        continue

    try:
        con = duckdb.connect()
        n = con.execute(f"SELECT count(*) FROM '{path}'").fetchone()[0]
        min_n = EXPECTED_MINIMUMS.get(key, 0)
        status = "OK   " if n >= min_n else "WARN "
        if n < min_n and not optional:
            all_ok = False
        print(f"  {status}  {key:12s}  {n:>10,} rows  (path: {path})")
    except Exception as e:
        print(f"  ERROR  {key:12s} → {e}")
        all_ok = False

print()
print("── EGFR spot-checks ─────────────────────────────────────")

# Reactome: EGFR should be in EGFR_PATHWAY family
if os.path.exists(config.PARQUET["reactome"]):
    con = duckdb.connect()
    n = con.execute(
        f"SELECT count(*) FROM '{config.PARQUET['reactome']}' WHERE entrez_id = ?",
        [EGFR_ENTREZ],
    ).fetchone()[0]
    flag = "OK" if n > 5 else "WARN — very few pathways, check download"
    print(f"  Reactome EGFR pathways : {n} [{flag}]")

# HPA: EGFR should have tissue entries
if os.path.exists(config.PARQUET["hpa"]):
    con = duckdb.connect()
    # Check which column holds the Ensembl ID
    cols = con.execute(f"DESCRIBE '{config.PARQUET['hpa']}'").fetchdf()["column_name"].tolist()
    gene_col = "Gene" if "Gene" in cols else cols[0]
    n = con.execute(
        f'SELECT count(*) FROM \'{config.PARQUET["hpa"]}\' WHERE "{gene_col}" = ?',
        [EGFR_ENSEMBL],
    ).fetchone()[0]
    flag = "OK" if n > 0 else "WARN — check Gene column name in HPA TSV"
    print(f"  HPA EGFR tissue rows   : {n} [{flag}]")

# GTEx: EGFR should exist
if os.path.exists(config.PARQUET["gtex"]):
    con = duckdb.connect()
    n = con.execute(
        f"SELECT count(*) FROM '{config.PARQUET['gtex']}' WHERE Name LIKE ?",
        [f"{EGFR_ENSEMBL}%"],
    ).fetchone()[0]
    flag = "OK" if n == 1 else "WARN — expected exactly 1 row"
    print(f"  GTEx EGFR row          : {n} [{flag}]")

print()
if all_ok:
    print("All checks passed. Ready for Phase 2.")
else:
    print("Some checks failed. Re-run setup/download_data.sh for missing files.")
    sys.exit(1)
