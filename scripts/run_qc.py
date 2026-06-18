#!/usr/bin/env python
import argparse
import json
from pathlib import Path

from runtime_env import configure_runtime_environment

configure_runtime_environment()

import scanpy as sc


def parse_args():
    parser = argparse.ArgumentParser(description="Run QC on a 10x Visium Space Ranger output directory.")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--visium-dir", required=True)
    parser.add_argument("--min-counts", type=int, default=500)
    parser.add_argument("--min-genes", type=int, default=200)
    parser.add_argument("--max-mito-pct", type=float, default=25)
    parser.add_argument("--output-h5ad", required=True)
    parser.add_argument("--output-json", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    adata = sc.read_visium(args.visium_dir)
    adata.var_names_make_unique()
    adata.obs["sample_id"] = args.sample_id

    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)

    before = adata.n_obs
    keep = (
        (adata.obs["total_counts"] >= args.min_counts)
        & (adata.obs["n_genes_by_counts"] >= args.min_genes)
        & (adata.obs["pct_counts_mt"] <= args.max_mito_pct)
    )
    adata = adata[keep].copy()

    metrics = {
        "sample_id": args.sample_id,
        "spots_before_filtering": int(before),
        "spots_after_filtering": int(adata.n_obs),
        "genes": int(adata.n_vars),
        "median_counts": float(adata.obs["total_counts"].median()),
        "median_genes": float(adata.obs["n_genes_by_counts"].median()),
        "median_mito_pct": float(adata.obs["pct_counts_mt"].median()),
        "filters": {
            "min_counts": args.min_counts,
            "min_genes": args.min_genes,
            "max_mito_pct": args.max_mito_pct,
        },
    }

    Path(args.output_json).write_text(json.dumps(metrics, indent=2) + "\n")
    adata.write_h5ad(args.output_h5ad)


if __name__ == "__main__":
    main()
