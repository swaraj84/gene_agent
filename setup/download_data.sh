#!/usr/bin/env bash
# Phase 1 — Download and convert all local parquet files.
# Run from gene_agent/setup/ with: bash download_data.sh
# Expected output: gene_agent/data/*.parquet  (~300 MB total)
set -euo pipefail

DATA_DIR="$(dirname "$0")/../data"
mkdir -p "$DATA_DIR"
cd "$DATA_DIR"

echo "=== Gene Target Intelligence — Phase 1 data setup ==="
echo "Destination: $(pwd)"

# ── 1. DGIdb — drug-gene interaction types (~40 MB) ──────────────────────────
echo ""
echo "[1/5] DGIdb interactions …"
curl -fSL "https://dgidb.org/data/monthly_tsvs/2024-Jan/interactions.tsv" \
     -o interactions.tsv
duckdb -c "
COPY (
  SELECT * FROM read_csv_auto('interactions.tsv', delim='\t')
) TO 'dgidb.parquet'
"
rm interactions.tsv
echo "      dgidb.parquet written"

# ── 2. Reactome — gene to pathway mapping (~50 MB) ────────────────────────────
echo ""
echo "[2/5] Reactome NCBI2Reactome …"
curl -fSL "https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt" \
     -o NCBI2Reactome_All_Levels.txt
duckdb -c "
COPY (
  SELECT
    column0 AS entrez_id,
    column1 AS reactome_id,
    column3 AS pathway_name,
    column5 AS species
  FROM read_csv_auto('NCBI2Reactome_All_Levels.txt', delim='\t', header=false)
  WHERE column5 = 'Homo sapiens'
) TO 'reactome.parquet'
"
rm NCBI2Reactome_All_Levels.txt
echo "      reactome.parquet written"

# ── 3. Human Protein Atlas — tissue expression (~90 MB) ──────────────────────
echo ""
echo "[3/5] HPA normal tissue …"
curl -fSL "https://www.proteinatlas.org/download/normal_tissue.tsv.zip" \
     -o normal_tissue.zip
unzip -q normal_tissue.zip
duckdb -c "
COPY (
  SELECT * FROM read_csv_auto('normal_tissue.tsv', delim='\t')
) TO 'hpa_tissue.parquet'
"
rm normal_tissue.tsv normal_tissue.zip
echo "      hpa_tissue.parquet written"

# ── 4. GTEx v11 — median TPM (~10 MB) ────────────────────────────────────────
# Keep in step with GTEX_RELEASE / GTEX_MEDIAN_URL in config.py.
echo ""
echo "[4/5] GTEx v11 median TPM (this may take a minute) …"
GTEX_FILE="GTEx_Analysis_2025-08-22_v11_RNASeQCv2.4.3_gene_median_tpm.gct.gz"
curl -fSL \
  "https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/${GTEX_FILE}" \
  -o "${GTEX_FILE}"
gunzip "${GTEX_FILE}"
GCT="${GTEX_FILE%.gz}"
# GCT format has 2 header rows (dimensions + blank), skip them
tail -n +3 "${GCT}" > gtex_median.tsv
duckdb -c "
COPY (
  SELECT * FROM read_csv_auto('gtex_median.tsv', delim='\t')
) TO 'gtex_median.parquet'
"
rm "${GCT}" gtex_median.tsv
echo "      gtex_median.parquet written"

# ── 5. PanglaoDB — cell type marker genes (~20 MB) ───────────────────────────
echo ""
echo "[5/5] PanglaoDB cell type markers …"
curl -fSL \
  "https://panglaodb.se/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz" \
  -o PanglaoDB_markers.tsv.gz
gunzip PanglaoDB_markers.tsv.gz
duckdb -c "
COPY (
  SELECT * FROM read_csv_auto('PanglaoDB_markers.tsv', delim='\t')
) TO 'panglaodb.parquet'
"
rm PanglaoDB_markers.tsv
echo "      panglaodb.parquet written"

echo ""
echo "=== Phase 1 complete. Run setup/validate_data.py to verify row counts. ==="
