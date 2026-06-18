#!/usr/bin/env python
import argparse

import pandas as pd
from runtime_env import configure_runtime_environment

configure_runtime_environment()

import scanpy as sc


PROGRAM_MARKERS = {
    "epithelial_tumor": ["EPCAM", "KRT8", "KRT18", "KRT19", "MUC1"],
    "t_cell": ["CD3D", "CD3E", "CD2", "TRAC", "IL7R"],
    "b_cell": ["MS4A1", "CD79A", "CD79B", "BANK1"],
    "myeloid": ["LYZ", "S100A8", "S100A9", "FCGR3A", "LST1"],
    "fibroblast_stroma": ["COL1A1", "COL1A2", "DCN", "LUM", "ACTA2"],
    "endothelial": ["PECAM1", "VWF", "KDR", "EMCN"],
    "proliferation": ["MKI67", "TOP2A", "PCNA", "UBE2C"],
    "hypoxia": ["CA9", "VEGFA", "ENO1", "LDHA", "SLC2A1"],
}


def parse_args():
    parser = argparse.ArgumentParser(description="Score interpretable marker programs.")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--input-h5ad", required=True)
    parser.add_argument("--output-h5ad", required=True)
    parser.add_argument("--program-scores-csv", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    adata = sc.read_h5ad(args.input_h5ad)
    available = set(adata.raw.var_names if adata.raw is not None else adata.var_names)

    score_columns = []
    for program, markers in PROGRAM_MARKERS.items():
        genes = [gene for gene in markers if gene in available]
        if len(genes) < 2:
            continue
        sc.tl.score_genes(adata, gene_list=genes, score_name=f"{program}_score", use_raw=True)
        score_columns.append(f"{program}_score")

    scores = adata.obs[score_columns].copy() if score_columns else pd.DataFrame(index=adata.obs_names)
    scores.insert(0, "barcode", scores.index)
    scores.insert(0, "sample_id", args.sample_id)
    scores.to_csv(args.program_scores_csv, index=False)
    adata.write_h5ad(args.output_h5ad)


if __name__ == "__main__":
    main()
