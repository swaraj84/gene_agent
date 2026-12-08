"""
Phase 1 — Download and convert all local parquet files.
Uses Python + DuckDB instead of the CLI tool.
Run from gene_agent/: python setup/download_data.py
Expected output: gene_agent/data/*.parquet  (~300 MB total)
"""
import os
import sys
import gzip
import shutil
import zipfile
import urllib.request

SCRIPT_DIR = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(SCRIPT_DIR, ".."))
import config
DATA_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "data"))
os.makedirs(DATA_DIR, exist_ok=True)

try:
    import duckdb
except ImportError:
    sys.exit("ERROR: duckdb not installed. Activate the gene_agent conda environment first.")

print("=== Gene Target Intelligence — Phase 1 data setup ===")
print(f"Destination: {DATA_DIR}\n")


def download(url: str, dest: str, label: str) -> None:
    """Download a file with a progress indicator."""
    print(f"  Downloading {label} …", end="", flush=True)
    urllib.request.urlretrieve(url, dest)
    mb = os.path.getsize(dest) / 1e6
    print(f" {mb:.1f} MB")


def to_parquet(src_tsv: str, parquet: str, sql: str | None = None) -> None:
    """Convert a TSV file to parquet via DuckDB, then remove the TSV."""
    con = duckdb.connect()
    if sql:
        con.execute(f"COPY ({sql}) TO '{parquet}'")
    else:
        con.execute(f"COPY (SELECT * FROM read_csv_auto('{src_tsv}', delim='\\t')) TO '{parquet}'")
    rows = con.execute(f"SELECT count(*) FROM '{parquet}'").fetchone()[0]
    print(f"  → {os.path.basename(parquet)} written  ({rows:,} rows)")
    os.remove(src_tsv)


# ── 1. DGIdb ─────────────────────────────────────────────────────────────────
print("[1/5] DGIdb drug-gene interactions (~40 MB)")
dgidb_tsv = os.path.join(DATA_DIR, "interactions.tsv")
dgidb_pq  = os.path.join(DATA_DIR, "dgidb.parquet")
download(
    "https://dgidb.org/data/monthly_tsvs/2024-Jan/interactions.tsv",
    dgidb_tsv,
    "DGIdb interactions.tsv",
)
to_parquet(dgidb_tsv, dgidb_pq)


# ── 2. Reactome ──────────────────────────────────────────────────────────────
print("\n[2/5] Reactome NCBI2Reactome_All_Levels (~50 MB)")
reactome_txt = os.path.join(DATA_DIR, "NCBI2Reactome_All_Levels.txt")
reactome_pq  = os.path.join(DATA_DIR, "reactome.parquet")
download(
    "https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt",
    reactome_txt,
    "NCBI2Reactome_All_Levels.txt",
)
to_parquet(
    reactome_txt,
    reactome_pq,
    sql=f"""
    SELECT
        column0 AS entrez_id,
        column1 AS reactome_id,
        column3 AS pathway_name,
        column5 AS species
    FROM read_csv_auto('{reactome_txt}', delim='\\t', header=false)
    WHERE column5 = 'Homo sapiens'
    """,
)


# ── 3. HPA — normal IHC tissue ───────────────────────────────────────────────
print("\n[3/5] Human Protein Atlas — normal IHC tissue (~6 MB zip, 1.2M rows)")
hpa_zip = os.path.join(DATA_DIR, "normal_ihc_data.tsv.zip")
hpa_pq  = os.path.join(DATA_DIR, "hpa_tissue.parquet")
download(
    "https://www.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip",
    hpa_zip,
    "normal_ihc_data.tsv.zip",
)
print("  Converting to Polars parquet (sorted by Gene) …", end="", flush=True)
import polars as _pl
with zipfile.ZipFile(hpa_zip, "r") as z:
    with z.open(z.namelist()[0]) as f:
        _df = _pl.read_csv(f, separator="\t", infer_schema_length=0).sort("Gene")
_df.write_parquet(hpa_pq, compression="zstd")
os.remove(hpa_zip)
print(f" done — {len(_df):,} rows")


# ── 4. HPA — mass spectrometry tissue abundance ───────────────────────────────
print("\n[4/6] Human Protein Atlas — MS tissue sample data (~9 MB zip, 1.2M rows)")
ms_zip = os.path.join(DATA_DIR, "ms_tissue_sample_data.tsv.zip")
ms_pq  = os.path.join(DATA_DIR, "hpa_ms.parquet")
download(
    "https://www.proteinatlas.org/download/tsv/ms_tissue_sample_data.tsv.zip",
    ms_zip,
    "ms_tissue_sample_data.tsv.zip",
)
print("  Converting to Polars parquet (sorted by Gene) …", end="", flush=True)
import polars as _pl2
with zipfile.ZipFile(ms_zip, "r") as z:
    with z.open(z.namelist()[0]) as f:
        _df2 = _pl2.read_csv(f, separator="\t", infer_schema_length=0, null_values=[""]) \
                   .with_columns(_pl2.col("Intensity").cast(_pl2.Float32, strict=False)) \
                   .sort("Gene")
_df2.write_parquet(ms_pq, compression="zstd")
os.remove(ms_zip)
print(f" done — {len(_df2):,} rows")


# ── 5. GTEx median TPM (release set in config.GTEX_RELEASE) ──────────────────
print(f"\n[5/6] GTEx {config.GTEX_RELEASE} median TPM (~10 MB compressed, wide format)")
GTEX_GZ   = config.GTEX_MEDIAN_FILE
GTEX_URL  = config.GTEX_MEDIAN_URL
gtex_gz   = os.path.join(DATA_DIR, GTEX_GZ)
gtex_gct  = gtex_gz[:-3]
gtex_tsv  = os.path.join(DATA_DIR, "gtex_median.tsv")
gtex_pq   = os.path.join(DATA_DIR, "gtex_median.parquet")

download(GTEX_URL, gtex_gz, "GTEx_gene_median_tpm.gct.gz")
print("  Decompressing …", end="", flush=True)
with gzip.open(gtex_gz, "rb") as f_in:
    with open(gtex_gct, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)
os.remove(gtex_gz)
print(" done")

# GCT format has 2 header rows (dimension line + blank); skip them
print("  Stripping GCT headers …", end="", flush=True)
with open(gtex_gct, "r") as f_in:
    with open(gtex_tsv, "w") as f_out:
        for i, line in enumerate(f_in):
            if i >= 2:
                f_out.write(line)
os.remove(gtex_gct)
print(" done")
to_parquet(gtex_tsv, gtex_pq)


# ── 5. PanglaoDB ─────────────────────────────────────────────────────────────
print("\n[6/6] PanglaoDB cell type markers (~20 MB)")
panglaodb_gz  = os.path.join(DATA_DIR, "PanglaoDB_markers.tsv.gz")
panglaodb_tsv = os.path.join(DATA_DIR, "PanglaoDB_markers.tsv")
panglaodb_pq  = os.path.join(DATA_DIR, "panglaodb.parquet")
download(
    "https://panglaodb.se/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz",
    panglaodb_gz,
    "PanglaoDB_markers.tsv.gz",
)
print("  Decompressing …", end="", flush=True)
with gzip.open(panglaodb_gz, "rb") as f_in:
    with open(panglaodb_tsv, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)
os.remove(panglaodb_gz)
print(" done")
to_parquet(panglaodb_tsv, panglaodb_pq)


print("\n=== Phase 1 complete. Run: python setup/validate_data.py ===")
