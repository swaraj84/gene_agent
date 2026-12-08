"""
One-time precompute: GTEx snRNA-seq h5ad → per-gene mean expression by cell type × tissue.

Output parquets (Polars-optimised, sorted by gene_symbol for fast predicate pushdown):
  data/gtex_scrna_atlas_expr.parquet    — 8 tissue atlas   (209k cells)
  data/gtex_scrna_immune_expr.parquet   — immune atlas     (14k cells)

After running this, queries drop from 15–20 s → <100 ms.

Run from gene_agent/:
    python setup/precompute_scrna.py
"""
import os, sys, time
import numpy as np
import polars as pl
import anndata as ad

SCRIPT_DIR = os.path.dirname(__file__)
DATA_DIR   = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "data"))

JOBS = [
    {
        "h5ad":    os.path.join(DATA_DIR, "gtex_scrna_atlas_obs.h5ad"),
        "out_pq":  os.path.join(DATA_DIR, "gtex_scrna_atlas_expr.parquet"),
        "label":   "8-tissue atlas",
        "ct_col":  "Broad cell type",
        "ts_col":  "Tissue Site Detail",
    },
    {
        "h5ad":    os.path.join(DATA_DIR, "gtex_scrna_immune_obs.h5ad"),
        "out_pq":  os.path.join(DATA_DIR, "gtex_scrna_immune_expr.parquet"),
        "label":   "immune atlas",
        "ct_col":  "broad",            # immune atlas uses 'broad' not 'Broad cell type'
        "ts_col":  "Tissue Site Detail",
    },
]


def compute_group_means(h5ad_path: str, ct_col: str, ts_col: str, label: str) -> pl.DataFrame:
    """
    Opens h5ad in backed (CSR) mode. For each cell_type × tissue group,
    slices the rows and computes per-gene mean expression.
    Peak RAM stays < 1 GB regardless of file size.
    """
    print(f"  Loading {label} obs metadata (backed)…")
    adata = ad.read_h5ad(h5ad_path, backed="r")
    n_cells, n_genes = adata.n_obs, adata.n_vars
    gene_symbols = list(adata.var_names)

    obs = adata.obs.copy()
    # Fallback column name lookup (handles orig vs lowercased names)
    ct_col  = next((c for c in obs.columns if c.lower().replace(" ","_") == ct_col.lower().replace(" ","_") or c == ct_col), ct_col)
    ts_col  = next((c for c in obs.columns if c.lower().replace(" ","_") == ts_col.lower().replace(" ","_") or c == ts_col), ts_col)

    obs["_group"] = obs[ct_col].astype(str) + "|||" + obs[ts_col].astype(str)
    groups = obs["_group"].unique().tolist()
    print(f"  {n_cells:,} cells · {n_genes:,} genes · {len(groups)} groups")

    # Pre-index cell positions per group (one lookup)
    group_idx = {g: np.where(obs["_group"].values == g)[0] for g in groups}

    records_ct, records_ts, records_gene, records_expr = [], [], [], []
    t0 = time.time()

    for i, grp in enumerate(groups, 1):
        ct, ts = grp.split("|||", 1)
        idx = group_idx[grp]

        # Row slice from CSR dataset — reads only those rows from HDF5
        X_sub = adata.X[idx, :]
        import scipy.sparse as sp
        if sp.issparse(X_sub):
            mean_expr = np.asarray(X_sub.mean(axis=0)).flatten()
        else:
            mean_expr = X_sub.mean(axis=0)

        # Keep only expressed genes (saves ~70-80% of rows)
        mask = mean_expr > 0
        n_expr = mask.sum()
        if n_expr == 0:
            continue

        records_ct.extend([ct] * n_expr)
        records_ts.extend([ts] * n_expr)
        records_gene.extend([gene_symbols[j] for j in np.where(mask)[0]])
        records_expr.extend(mean_expr[mask].tolist())

        if i % 20 == 0 or i == len(groups):
            elapsed = time.time() - t0
            print(f"  [{i}/{len(groups)}] {elapsed:.1f}s — {len(records_gene):,} non-zero entries so far")

    print(f"  Building Polars DataFrame ({len(records_gene):,} rows)…")
    df = pl.DataFrame({
        "gene_symbol": records_gene,
        "cell_type":   records_ct,
        "tissue":      records_ts,
        "mean_expr":   pl.Series(records_expr, dtype=pl.Float32),
    }).sort("gene_symbol")

    return df


def main():
    for job in JOBS:
        if not os.path.exists(job["h5ad"]):
            print(f"SKIP {job['label']}: {job['h5ad']} not found")
            continue

        print(f"\n=== {job['label']} ===")
        t0 = time.time()
        df = compute_group_means(job["h5ad"], job["ct_col"], job["ts_col"], job["label"])
        df.write_parquet(job["out_pq"], compression="zstd")
        elapsed = time.time() - t0

        # Sanity check — lookup EGFR
        check = pl.scan_parquet(job["out_pq"]).filter(pl.col("gene_symbol") == "EGFR").collect()
        print(f"  Written: {job['out_pq']}")
        print(f"  Rows: {len(df):,}  |  EGFR rows: {len(check)}  |  Time: {elapsed:.1f}s")
        if len(check):
            print(f"  EGFR top hit: {check.sort('mean_expr', descending=True).row(0)}")

    print("\n=== Precompute complete ===")
    print("Query speed test (EGFR):")
    for job in JOBS:
        if not os.path.exists(job["out_pq"]):
            continue
        t = time.time()
        for _ in range(5):
            pl.scan_parquet(job["out_pq"]).filter(pl.col("gene_symbol") == "EGFR").collect()
        avg_ms = (time.time() - t) / 5 * 1000
        print(f"  {job['label']}: {avg_ms:.1f} ms avg")


if __name__ == "__main__":
    main()
