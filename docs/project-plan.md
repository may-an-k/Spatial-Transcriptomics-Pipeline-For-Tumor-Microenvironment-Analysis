# Project Plan

## Core Biological Story

Use public spatial transcriptomics cancer data to identify tumor microenvironment niches and connect them to interpretable biological programs.

Example question:

> Which spatial domains contain tumor epithelial, immune, stromal, hypoxic, and proliferative programs, and how are these programs arranged within the tissue?

## What To Show On GitHub

- `main.nf` runs the analysis from Space Ranger output to report.
- `scripts/` contains modular analysis stages.
- `config/datasets.yaml` documents public datasets and biological questions.
- `results/` should include small example tables or screenshots, not large raw data.
- `docs/` should include the case-study interpretation and figures.

## Case Study Outline

1. Dataset and tissue context
2. QC summary and filtering rationale
3. Unsupervised spatial domains
4. Marker genes for each domain
5. Spatially variable genes
6. Neighborhood enrichment between domains
7. Marker program scoring
8. Translational interpretation
9. Limitations and validation plan

## Public Demo Dataset

The downloader manifest includes a classic 10x Genomics Visium human breast cancer sample:

- Dataset key: `visium_human_breast_cancer`
- Sample ID: `V1_Breast_Cancer_Block_A_Section_1`
- Required files: filtered feature-barcode matrix and spatial image/position assets

Download it with:

```bash
python scripts/download_10x_visium.py --dataset visium_human_breast_cancer --output-dir data/10x
```

## Stretch Goals

- Add `cell2location`, `Tangram`, `RCTD`, or Seurat label transfer with a matched scRNA-seq reference.
- Add pathway scoring with MSigDB Hallmark gene sets.
- Add histology image feature extraction.
- Add CI with a tiny synthetic AnnData object.
- Add a Streamlit dashboard for interactive exploration.
