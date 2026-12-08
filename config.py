import os

# Load .env file if present
try:
    from dotenv import load_dotenv
    load_dotenv(os.path.join(os.path.dirname(__file__), ".env"), override=False)
except ImportError:
    pass

# ── API credentials & model ───────────────────────────────────────────────────
GROQ_API_KEY = os.environ.get("GROQ_API_KEY", "")
# llama-3.1-8b-instant was retired by Groq (requests now return 404 model_not_found).
GROQ_MODEL   = os.environ.get("GROQ_MODEL", "openai/gpt-oss-120b")

# ── Data paths (relative to gene_agent/) ──────────────────────────────────────
DATA_DIR = "data"

PARQUET = {
    "dgidb":      f"{DATA_DIR}/dgidb.parquet",
    "reactome":   f"{DATA_DIR}/reactome.parquet",
    "hpa":        f"{DATA_DIR}/hpa_tissue.parquet",
    "hpa_ms":     f"{DATA_DIR}/hpa_ms.parquet",
    "gtex":       f"{DATA_DIR}/gtex_median.parquet",
    "panglaodb":  f"{DATA_DIR}/panglaodb.parquet",
    "lincs_sigs": f"{DATA_DIR}/lincs_ko_sigs.parquet",
}

# ── GTEx bulk release ─────────────────────────────────────────────────────────
# The release behind data/gtex_median.parquet (74,628 genes x 68 tissues,
# GENCODE v39 IDs). Used for UI labels and by setup/download_data.py; keep the
# URL in setup/download_data.sh in step when changing it.
GTEX_RELEASE     = "v11"
GTEX_N_TISSUES   = 68
GTEX_MEDIAN_FILE = "GTEx_Analysis_2025-08-22_v11_RNASeQCv2.4.3_gene_median_tpm.gct.gz"
GTEX_MEDIAN_URL  = ("https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/"
                    + GTEX_MEDIAN_FILE)

# ── Token-optimisation limits (items sent to LLM) ─────────────────────────────
MAX_DISEASES      = 5
MAX_DRUGS         = 5
MAX_PATHWAYS      = 10
MAX_PERTURBATIONS = 5
