#!/usr/bin/env python
import argparse
from pathlib import Path

import pandas as pd
from runtime_env import configure_runtime_environment

configure_runtime_environment()

import scanpy as sc
from jinja2 import Template


TEMPLATE = """
<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>{{ sample_id }} spatial transcriptomics report</title>
  <style>
    body { font-family: Arial, sans-serif; margin: 40px; line-height: 1.45; color: #222; }
    h1, h2 { color: #17324d; }
    table { border-collapse: collapse; width: 100%; margin: 16px 0; }
    th, td { border: 1px solid #ddd; padding: 6px 8px; font-size: 13px; }
    th { background: #f3f6f8; text-align: left; }
    code { background: #f6f6f6; padding: 2px 4px; }
  </style>
</head>
<body>
  <h1>{{ sample_id }} Spatial Transcriptomics Report</h1>
  <h2>Dataset Summary</h2>
  <p>{{ n_spots }} tissue spots and {{ n_genes }} genes after filtering.</p>

  <h2>Top Spatially Variable Genes</h2>
  {{ spatial_table }}

  <h2>Strongest Cluster Neighborhood Enrichments</h2>
  {{ neighborhood_table }}

  <h2>Interpretation Checklist</h2>
  <ul>
    <li>Do spatially variable genes map to known tumor, immune, stromal, or tissue architecture programs?</li>
    <li>Do enriched cluster neighborhoods suggest plausible biological niches?</li>
    <li>Which findings could motivate validation using pathology review, IHC, IF, or external cohorts?</li>
  </ul>

  <h2>Limitations</h2>
  <p>
    This report uses spot-level expression and marker scoring. For stronger cell-type claims,
    add reference-based deconvolution or single-cell label transfer and validate against tissue morphology.
  </p>
</body>
</html>
"""


def parse_args():
    parser = argparse.ArgumentParser(description="Build an HTML report from pipeline outputs.")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--processed-h5ad", required=True)
    parser.add_argument("--spatial-genes-csv", required=True)
    parser.add_argument("--neighborhood-csv", required=True)
    parser.add_argument("--program-scores-csv", required=True)
    parser.add_argument("--output-html", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    adata = sc.read_h5ad(args.processed_h5ad)
    spatial = pd.read_csv(args.spatial_genes_csv).head(20)
    neighborhood = (
        pd.read_csv(args.neighborhood_csv)
        .sort_values("zscore", ascending=False)
        .head(20)
    )

    html = Template(TEMPLATE).render(
        sample_id=args.sample_id,
        n_spots=adata.n_obs,
        n_genes=adata.n_vars,
        spatial_table=spatial.to_html(index=False),
        neighborhood_table=neighborhood.to_html(index=False),
    )
    Path(args.output_html).write_text(html)


if __name__ == "__main__":
    main()
