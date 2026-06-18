#!/usr/bin/env python
import argparse

import pandas as pd
from runtime_env import configure_runtime_environment

configure_runtime_environment()

import squidpy as sq
import scanpy as sc


def parse_args():
    parser = argparse.ArgumentParser(description="Run spatial statistics on processed Visium data.")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--input-h5ad", required=True)
    parser.add_argument("--spatial-genes-csv", required=True)
    parser.add_argument("--neighborhood-csv", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    adata = sc.read_h5ad(args.input_h5ad)

    sq.gr.spatial_neighbors(adata)
    sq.gr.spatial_autocorr(adata, mode="moran", n_jobs=1, show_progress_bar=False)
    spatial_genes = adata.uns["moranI"].reset_index().rename(columns={"index": "gene"})
    spatial_genes.insert(0, "sample_id", args.sample_id)
    spatial_genes.to_csv(args.spatial_genes_csv, index=False)

    sq.gr.nhood_enrichment(adata, cluster_key="cluster", n_jobs=1, show_progress_bar=False)
    zscore = adata.uns["cluster_nhood_enrichment"]["zscore"]
    clusters = list(adata.obs["cluster"].cat.categories)
    enrichment = pd.DataFrame(zscore, index=clusters, columns=clusters)
    enrichment.index.name = "source_cluster"
    enrichment = enrichment.reset_index().melt(
        id_vars="source_cluster",
        var_name="target_cluster",
        value_name="zscore",
    )
    enrichment.insert(0, "sample_id", args.sample_id)
    enrichment.to_csv(args.neighborhood_csv, index=False)


if __name__ == "__main__":
    main()
