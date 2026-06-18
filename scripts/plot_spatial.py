#!/usr/bin/env python
import argparse
import math
import warnings
from pathlib import Path

import pandas as pd
from runtime_env import configure_runtime_environment


def parse_args():
    parser = argparse.ArgumentParser(description="Generate static spatial transcriptomics figures.")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--processed-h5ad", required=True)
    parser.add_argument("--annotated-h5ad", required=True)
    parser.add_argument("--spatial-genes-csv", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--top-spatial-genes", type=int, default=6)
    parser.add_argument("--figure-dpi", type=int, default=200)
    parser.add_argument("--spot-size", type=float, default=None)
    return parser.parse_args()


def get_available_genes(adata):
    if adata.raw is not None:
        return set(adata.raw.var_names)
    return set(adata.var_names)


def select_top_spatial_genes(spatial_genes, available_genes, top_n):
    if "gene" not in spatial_genes.columns or "I" not in spatial_genes.columns:
        raise ValueError("Spatial genes CSV must contain 'gene' and 'I' columns.")

    selected = []
    missing = []
    ranked = spatial_genes.sort_values("I", ascending=False)
    for gene in ranked["gene"]:
        if gene in available_genes:
            selected.append(gene)
        else:
            missing.append(gene)
        if len(selected) == top_n:
            break

    if missing:
        warnings.warn(
            f"Skipped {len(missing)} spatial genes that were not present in AnnData.",
            stacklevel=2,
        )
    return selected


def detect_program_score_columns(obs):
    return [column for column in obs.columns if column.endswith("_score")]


def plot_spatial_grid(sc, adata, color, output_path, figure_dpi, spot_size=None, cmap=None):
    import matplotlib.pyplot as plt

    color_values = [color] if isinstance(color, str) else list(color)
    n_panels = len(color_values)
    ncols = min(3, n_panels)
    nrows = math.ceil(n_panels / ncols)
    size = 4.2

    fig, axes = plt.subplots(nrows, ncols, figsize=(size * ncols, size * nrows), squeeze=False)
    axes_flat = axes.ravel()

    for ax, value in zip(axes_flat, color_values):
        kwargs = {
            "color": value,
            "img_key": "hires",
            "show": False,
            "ax": ax,
            "title": value,
        }
        if spot_size is not None:
            kwargs["spot_size"] = spot_size
        if cmap is not None:
            kwargs["cmap"] = cmap
        if value == "cluster":
            kwargs["legend_loc"] = "right margin"
        sc.pl.spatial(adata, **kwargs)

    for ax in axes_flat[n_panels:]:
        ax.axis("off")

    fig.tight_layout()
    fig.savefig(output_path, dpi=figure_dpi, bbox_inches="tight")
    plt.close(fig)


def main():
    args = parse_args()

    configure_runtime_environment()

    import matplotlib

    matplotlib.use("Agg")
    import scanpy as sc

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    processed = sc.read_h5ad(args.processed_h5ad)
    annotated = sc.read_h5ad(args.annotated_h5ad)
    spatial_genes = pd.read_csv(args.spatial_genes_csv)

    if "cluster" not in processed.obs:
        raise SystemExit("Processed AnnData does not contain a 'cluster' column.")

    cluster_path = outdir / f"{args.sample_id}.cluster_spatial.png"
    plot_spatial_grid(
        sc,
        processed,
        "cluster",
        cluster_path,
        figure_dpi=args.figure_dpi,
        spot_size=args.spot_size,
    )

    selected_genes = select_top_spatial_genes(
        spatial_genes,
        get_available_genes(processed),
        args.top_spatial_genes,
    )
    if not selected_genes:
        raise SystemExit("No top Moran's I genes were found in the processed AnnData.")

    genes_path = outdir / f"{args.sample_id}.top_moran_genes.png"
    plot_spatial_grid(
        sc,
        processed,
        selected_genes,
        genes_path,
        figure_dpi=args.figure_dpi,
        spot_size=args.spot_size,
        cmap="magma",
    )

    score_columns = detect_program_score_columns(annotated.obs)
    if not score_columns:
        raise SystemExit("Annotated AnnData does not contain any '*_score' columns.")

    scores_path = outdir / f"{args.sample_id}.program_scores.png"
    plot_spatial_grid(
        sc,
        annotated,
        score_columns,
        scores_path,
        figure_dpi=args.figure_dpi,
        spot_size=args.spot_size,
        cmap="viridis",
    )


if __name__ == "__main__":
    main()
