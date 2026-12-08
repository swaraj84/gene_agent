"""
Tissue and cell-type expression from:
  - GTEx bulk (config.GTEX_RELEASE, currently v11) — median TPM per tissue (local parquet)
  - GTEx snRNA-seq atlas       — cell-type composition per tissue (local obs parquet + h5ad)
  - Human Protein Atlas (HPA)  — protein level per tissue (local parquet, if downloaded)
  - CellxGene Census           — Phase 3 (streams, no local download needed)
"""
import os
import duckdb
import sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import config


# ── HPA tissue expression ──────────────────────────────────────────────────────

_LEVEL_ORDER = {"High": 1, "Medium": 2, "Low": 3, "Not detected": 4}


def _fetch_hpa(ensembl_id: str, gene_symbol: str = "") -> list[dict]:
    """
    Reads hpa_tissue.parquet (from normal_ihc_data.tsv.zip, sorted by Gene).
    Columns: Gene, Gene name, Tissue, IHC tissue name, Cell type, Level, Reliability
    Falls back to gene symbol lookup when the Ensembl ID returns no rows (alternate loci).
    """
    parquet = config.PARQUET["hpa"]
    if not os.path.exists(parquet):
        print(f"[expression] WARNING: {parquet} not found — run setup/download_data.py first")
        return []
    try:
        import polars as pl  # noqa: PLC0415

        base_id = ensembl_id.split(".")[0]
        scanner = pl.scan_parquet(parquet)
        df = scanner.filter(pl.col("Gene") == base_id).select(
            ["Tissue", "Cell type", "Level", "Reliability"]
        ).collect()

        # Fallback: Ensembl ID returned no rows — try gene symbol
        if df.is_empty() and gene_symbol:
            df = pl.scan_parquet(parquet).filter(
                pl.col("Gene name") == gene_symbol
            ).select(["Tissue", "Cell type", "Level", "Reliability"]).collect()

        if df.is_empty():
            return []

        df = df.with_columns(
            pl.col("Level").replace(_LEVEL_ORDER, default=5).alias("_order")
        ).sort("_order").drop("_order")

        return [
            {
                "tissue":        r["Tissue"],
                "cell_type":     r["Cell type"],
                "protein_level": r["Level"],
                "reliability":   r["Reliability"],
            }
            for r in df.head(30).to_dicts()
        ]
    except Exception as e:
        print(f"[expression] HPA fetch failed: {e}")
        return []


# ── HPA mass spectrometry tissue abundance ─────────────────────────────────────

def _fetch_hpa_ms(ensembl_id: str, gene_symbol: str = "") -> list[dict]:
    """
    Reads hpa_ms.parquet (from ms_tissue_sample_data.tsv.zip, sorted by Gene).
    Columns: Gene, Gene name, sample_name, Tissue, replicate_nr, Intensity (Float32, NaN = not detected)
    Returns mean intensity per tissue across replicates, descending order.
    Falls back to gene symbol lookup when the Ensembl ID returns no rows (alternate loci).
    """
    parquet = config.PARQUET["hpa_ms"]
    if not os.path.exists(parquet):
        print(f"[expression] WARNING: {parquet} not found — run setup/download_data.py first")
        return []
    try:
        import polars as pl  # noqa: PLC0415

        base_id = ensembl_id.split(".")[0]

        def _aggregate(scan_df):
            return (
                scan_df
                .group_by("Tissue")
                .agg(pl.col("Intensity").mean().alias("mean_intensity"))
                .sort("mean_intensity", descending=True, nulls_last=True)
                .collect()
            )

        df = _aggregate(pl.scan_parquet(parquet).filter(pl.col("Gene") == base_id))

        # Fallback: Ensembl ID returned no rows — try gene symbol
        if df.is_empty() and gene_symbol:
            df = _aggregate(
                pl.scan_parquet(parquet).filter(pl.col("Gene name") == gene_symbol)
            )

        if df.is_empty():
            return []

        return [
            {"tissue": r["Tissue"], "ms_intensity": round(r["mean_intensity"], 1)}
            for r in df.to_dicts()
            if r["mean_intensity"] is not None
        ]
    except Exception as e:
        print(f"[expression] HPA MS fetch failed: {e}")
        return []


# ── GTEx median TPM ────────────────────────────────────────────────────────────

def _fetch_gtex(ensembl_id: str, gene_symbol: str = "") -> list[dict]:
    """
    GTEx parquet is wide-format: Name (Ensembl + version), Description (symbol), then 68 tissue columns
    (v11: 54 tissues plus LCM sub-compartments such as Colon_Transverse_Mucosa).
    Falls back to symbol lookup (Description column) when Ensembl ID returns no rows (alternate loci).
    """
    parquet = config.PARQUET["gtex"]
    if not os.path.exists(parquet):
        print(f"[expression] WARNING: {parquet} not found — run setup/download_data.sh first")
        return []
    try:
        base_id = ensembl_id.split(".")[0]
        con = duckdb.connect()

        df = con.execute(
            f"SELECT * FROM '{parquet}' WHERE Name LIKE ? LIMIT 1",
            [f"{base_id}%"],
        ).df()

        # Fallback: Ensembl ID not found — try gene symbol via Description column
        if df.empty and gene_symbol:
            df = con.execute(
                f"SELECT * FROM '{parquet}' WHERE Description = ? LIMIT 1",
                [gene_symbol],
            ).df()

        if df.empty:
            return []

        row = df.iloc[0]
        tissues = [
            (col, float(val))
            for col, val in row.items()
            if col not in ("Name", "Description") and val is not None
        ]
        tissues.sort(key=lambda x: -x[1])
        return [{"tissue": t[0], "rna_tpm": round(t[1], 2)} for t in tissues[:25]]
    except Exception as e:
        print(f"[expression] GTEx fetch failed: {e}")
        return []


# ── GTEx snRNA-seq cell-type expression (Polars fast path) ────────────────────

# Pre-computed by setup/precompute_scrna.py — sorted by gene_symbol for predicate pushdown
_SCRNA_PARQUETS = [
    "data/gtex_scrna_atlas_expr.parquet",   # 8-tissue atlas  (114 cell-type × tissue groups)
    "data/gtex_scrna_immune_expr.parquet",  # immune atlas    (36 groups)
]


def _fetch_gtex_scrna(ensembl_id: str, gene_symbol: str = "") -> list[dict]:
    """
    Sub-100 ms Polars scan of pre-computed mean expression parquets.
    Falls back to cell-type composition (no gene filter) if parquets are missing.
    Build parquets once with: python setup/precompute_scrna.py
    """
    available = [p for p in _SCRNA_PARQUETS if os.path.exists(p)]
    if not available:
        return _scrna_composition_fallback()

    try:
        import polars as pl  # noqa: PLC0415

        target = gene_symbol if gene_symbol else ensembl_id
        frames = []
        for pq in available:
            df = (
                pl.scan_parquet(pq)
                .filter(pl.col("gene_symbol") == target)
                .collect()
            )
            if not df.is_empty():
                frames.append(df)

        if not frames:
            return []

        combined = pl.concat(frames).sort("mean_expr", descending=True).head(20)
        return [
            {
                "cell_type": r["cell_type"],
                "tissue":    r["tissue"],
                "mean_expr": round(r["mean_expr"], 4),
            }
            for r in combined.to_dicts()
        ]

    except Exception as e:
        print(f"[expression] Polars snRNA-seq lookup failed: {e}")
        return _scrna_composition_fallback()


def _scrna_composition_fallback() -> list[dict]:
    """Cell-type abundance (no gene filter) when expression parquets aren't built yet."""
    obs_pq = "data/gtex_scrna_atlas_obs.parquet"
    if not os.path.exists(obs_pq):
        return []
    try:
        con = duckdb.connect()
        df = con.execute(
            f"""SELECT broad_cell_type AS cell_type, tissue_site_detail AS tissue,
                       count(*) AS mean_expr
                FROM '{obs_pq}' GROUP BY 1, 2 ORDER BY 3 DESC LIMIT 20"""
        ).df()
        return df.to_dict(orient="records")
    except Exception:
        return []


# ── CellxGene Census (Phase 3 — optional) ─────────────────────────────────────

def _fetch_cellxgene(ensembl_id: str, gene_symbol: str = "") -> list[dict]:
    """
    Streams per-cell-type expression from CellxGene Census (no local download).
    Requires: pip install cellxgene-census
    Returns [] gracefully if the package isn't installed.
    """
    try:
        import cellxgene_census  # noqa: PLC0415
        with cellxgene_census.open_soma() as census:
            human = census["census_data"]["homo_sapiens"]
            query_gene = gene_symbol or ensembl_id
            # Gene expression summarised by cell_type and tissue
            df = human["obs"].read(
                value_filter=f"feature_name == '{query_gene}'",
                column_names=["cell_type", "tissue", "raw_mean_reads_per_cell"],
            ).concat().to_pandas()
        if df.empty:
            return []
        df = df.groupby(["cell_type", "tissue"])["raw_mean_reads_per_cell"].mean().reset_index()
        df = df.sort_values("raw_mean_reads_per_cell", ascending=False).head(20)
        return [
            {
                "cell_type": row["cell_type"],
                "tissue":    row["tissue"],
                "mean_expr": round(row["raw_mean_reads_per_cell"], 4),
            }
            for _, row in df.iterrows()
        ]
    except ImportError:
        return []   # cellxgene-census not installed — Phase 3 feature, skip silently
    except Exception as e:
        print(f"[expression] CellxGene fetch failed: {e}")
        return []


# ── Public interface ───────────────────────────────────────────────────────────

def fetch(ensembl_id: str, gene_symbol: str = "") -> dict:
    """
    Returns:
      {
        "tissue":    [{"tissue", "rna_tpm"}, ...],          # GTEx
        "protein":   [{"tissue", "cell_type", "protein_level", "reliability"}, ...],  # HPA
        "cell_type": [{"cell_type", "tissue", "mean_expr"}, ...]  # CellxGene (Phase 3)
      }
    """
    # Cell type: try GTEx snRNA-seq first (local), then CellxGene Census (streaming)
    scrna = _fetch_gtex_scrna(ensembl_id, gene_symbol)
    cell_type = scrna if scrna else _fetch_cellxgene(ensembl_id, gene_symbol)

    return {
        "tissue":      _fetch_gtex(ensembl_id, gene_symbol),
        "protein":     _fetch_hpa(ensembl_id, gene_symbol),
        "protein_ms":  _fetch_hpa_ms(ensembl_id, gene_symbol),
        "cell_type":   cell_type,
    }
