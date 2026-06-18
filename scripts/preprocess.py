#!/usr/bin/env python
import argparse

import pandas as pd
from runtime_env import configure_runtime_environment

configure_runtime_environment()

import scanpy as sc


def parse_args():
    parser = argparse.ArgumentParser(description="Normalize, cluster, and identify marker genes.")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--input-h5ad", required=True)
    parser.add_argument("--n-top-genes", type=int, default=3000)
    parser.add_argument("--resolution", type=float, default=0.6)
    parser.add_argument("--output-h5ad", required=True)
    parser.add_argument("--markers-csv", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    adata = sc.read_h5ad(args.input_h5ad)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata
    sc.pp.highly_variable_genes(adata, n_top_genes=args.n_top_genes, flavor="seurat")
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=args.resolution, key_added="cluster")
    sc.tl.rank_genes_groups(adata, groupby="cluster", method="wilcoxon")

    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers.insert(0, "sample_id", args.sample_id)
    markers.to_csv(args.markers_csv, index=False)
    adata.write_h5ad(args.output_h5ad)


if __name__ == "__main__":
    main()
