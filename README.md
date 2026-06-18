# Spatial Transcriptomics Pipeline For Tumor Microenvironment Analysis

This project is a reproducible spatial transcriptomics workflow for analyzing 10x Genomics Visium cancer tissue sections. The goal is to move from raw spot-level expression data to biologically interpretable tissue domains, spatially patterned genes, and translational hypotheses about the tumor microenvironment.

The demo case study uses a public human breast cancer Visium sample:

```text
V1_Breast_Cancer_Block_A_Section_1
```

The biological question is:

> Can spatial transcriptomics identify tumor, stromal, immune, proliferative, hypoxic, and endothelial tissue programs, and can their spatial organization suggest biologically meaningful tumor microenvironment niches?

This repository is intended to show both technical proficiency and biological reasoning: reproducible pipeline development, spatial omics analysis, quality control, tissue-domain interpretation, and translational framing.

## What This Pipeline Does

The pipeline starts from a 10x Visium Space Ranger-style `outs/` directory and produces filtered AnnData objects, marker tables, spatial statistics, marker program scores, static spatial figures, and an HTML report.

```mermaid
flowchart LR
    A["10x Visium outs directory"] --> B["Spot QC"]
    B --> C["Normalize and log-transform"]
    C --> D["Highly variable genes and PCA"]
    D --> E["Leiden tissue-domain clustering"]
    E --> F["Cluster marker genes"]
    E --> G["Spatial neighbor graph"]
    G --> H["Moran's I spatial genes"]
    G --> I["Cluster neighborhood enrichment"]
    E --> J["Marker program scoring"]
    H --> K["Static spatial figures"]
    I --> K
    J --> K
    K --> L["HTML report"]
```

Core analysis steps:

- Download a public 10x Visium breast cancer sample.
- Read expression, tissue image, scalefactors, and spatial coordinates with Scanpy.
- Filter low-quality spots using total counts, detected genes, and mitochondrial percentage.
- Normalize, log-transform, select highly variable genes, run PCA/UMAP, and cluster spots with Leiden.
- Identify marker genes for each expression-defined tissue domain.
- Build a spatial neighbor graph using spot coordinates.
- Rank spatially variable genes with Moran's I.
- Quantify which clusters are spatial neighbors more often than expected.
- Score interpretable marker programs for tumor epithelial, immune, stromal, endothelial, proliferative, and hypoxic biology.
- Generate static PNG figures for tissue-domain clusters, top spatial genes, and marker programs.

## Spatial Transcriptomics Concepts

If you are comfortable with bulk RNA-seq or single-cell RNA-seq, the most important shift is the unit of observation.

In classic 10x Visium, each observation is a **spot**, not a single cell. A spot captures RNA from a small circular tissue region and may contain multiple cells. That means a cluster should usually be interpreted as a **spatial tissue domain** or **mixed cell-state neighborhood**, not a purified cell type.

The tissue image and coordinate files are not cosmetic. They let us ask questions that ordinary transcriptomics cannot answer:

- Are gene programs spatially localized or broadly mixed?
- Do tumor-like regions sit next to stromal or immune-enriched regions?
- Are proliferative or hypoxic signatures restricted to specific tissue structures?
- Which genes are not only differentially expressed, but spatially organized?

Two analyses are especially spatial:

- **Moran's I**: measures whether nearby spots have similar expression for a gene. High values suggest spatially patterned biology.
- **Neighborhood enrichment**: tests whether clusters occur next to one another more often than expected. This helps identify tissue interfaces such as tumor-stromal or immune-adjacent niches.

## Repository Structure

```text
.
├── config/
│   ├── datasets.yaml
│   └── downloads.yaml
├── docs/
│   └── project-plan.md
├── main.nf
├── nextflow.config
├── scripts/
│   ├── build_report.py
│   ├── deconvolution.py
│   ├── download_10x_visium.py
│   ├── plot_spatial.py
│   ├── preprocess.py
│   ├── run_qc.py
│   ├── runtime_env.py
│   └── spatial_stats.py
├── tests/
│   └── test_config.py
└── environment.yml
```

Generated outputs are written under `results/`. Large raw data and generated analysis files should generally not be committed to GitHub unless they are small example artifacts or screenshots.

## Input Data

The pipeline expects a classic 10x Visium Space Ranger-style `outs/` directory containing:

```text
outs/
├── filtered_feature_bc_matrix.h5
└── spatial/
    ├── tissue_positions.csv or tissue_positions_list.csv
    ├── scalefactors_json.json
    ├── tissue_hires_image.png
    └── tissue_lowres_image.png
```

The expression matrix provides gene counts per spot. The `spatial/` directory provides the coordinates and tissue image needed to overlay molecular measurements on histology.

## How To Run

Create the Conda environment:

```bash
conda env create -f environment.yml
conda activate spatial-transcriptomics
```

Download the public 10x Genomics breast cancer demo sample:

```bash
python scripts/download_10x_visium.py \
  --dataset visium_human_breast_cancer \
  --output-dir data/10x
```

This creates:

```text
data/10x/V1_Breast_Cancer_Block_A_Section_1/outs
```

Run the pipeline:

```bash
nextflow run main.nf \
  --sample_id V1_Breast_Cancer_Block_A_Section_1 \
  --visium_dir data/10x/V1_Breast_Cancer_Block_A_Section_1/outs \
  --outdir results
```

Resume an interrupted or failed run:

```bash
nextflow run main.nf \
  --sample_id V1_Breast_Cancer_Block_A_Section_1 \
  --visium_dir data/10x/V1_Breast_Cancer_Block_A_Section_1/outs \
  --outdir results \
  -resume
```

Useful parameters in `nextflow.config`:

```text
min_counts = 500
min_genes = 200
max_mito_pct = 25
n_top_genes = 3000
resolution = 0.6
top_spatial_genes = 6
figure_dpi = 200
spot_size = null
```

These control spot QC, highly variable gene selection, clustering granularity, and figure generation.

## Outputs And Interpretation

### `results/qc`

Key files:

```text
results/qc/V1_Breast_Cancer_Block_A_Section_1.qc.h5ad
results/qc/V1_Breast_Cancer_Block_A_Section_1.qc_metrics.json
```

The QC step reports spot-level sequencing depth, detected genes, and mitochondrial fraction. In the current demo run:

```text
spots retained: 3,798 / 3,798
genes: 36,601
median counts per spot: 20,761.5
median detected genes per spot: 6,026.5
median mitochondrial percentage: 3.5%
```

Biological interpretation: these metrics suggest the tissue section has strong RNA capture and no obvious global mitochondrial-quality problem. In spatial data, filtering should be cautious because low-RNA regions can sometimes reflect real tissue structures rather than failed spots.

### `results/preprocessed`

Key files:

```text
results/preprocessed/V1_Breast_Cancer_Block_A_Section_1.processed.h5ad
results/preprocessed/V1_Breast_Cancer_Block_A_Section_1.markers.csv
```

The processed AnnData contains normalized expression, PCA/UMAP coordinates, and Leiden clusters. The marker table ranks genes enriched in each cluster.

Example cluster markers from the demo include:

```text
C3, TIMP1, VIM, DCN, COL6A2, BGN
```

These genes are consistent with stromal, extracellular matrix, inflammatory, or tissue-remodeling biology. The correct interpretation is not “this cluster is one cell type,” but rather “this spatial domain is enriched for a stromal/inflammatory program.”

### `results/spatial`

Key files:

```text
results/spatial/V1_Breast_Cancer_Block_A_Section_1.spatial_genes.csv
results/spatial/V1_Breast_Cancer_Block_A_Section_1.neighborhood_enrichment.csv
```

`spatial_genes.csv` ranks genes by Moran's I. Top spatially patterned genes in the current run include:

```text
MGP, COX6C, MALAT1, CRISP3, CPB1, IGHG3
```

These genes are interesting because their expression is not randomly scattered across the tissue. They form spatial patterns, which can point to tissue architecture, tumor/stromal compartmentalization, immune-rich regions, or technical/morphology-associated gradients that require biological review.

`neighborhood_enrichment.csv` reports which clusters are adjacent more or less often than expected. High positive z-scores suggest spatially coherent domains or enriched interfaces. Negative z-scores suggest spatial separation.

### `results/annotation`

Key files:

```text
results/annotation/V1_Breast_Cancer_Block_A_Section_1.annotated.h5ad
results/annotation/V1_Breast_Cancer_Block_A_Section_1.program_scores.csv
```

The annotation step scores marker programs:

```text
epithelial_tumor_score
t_cell_score
b_cell_score
myeloid_score
fibroblast_stroma_score
endothelial_score
proliferation_score
hypoxia_score
```

These marker-based program scores summarize interpretable biology across the tissue. A high `fibroblast_stroma_score`, for example, means a spot has expression consistent with fibroblast/stromal activity. Because Visium spots capture local tissue neighborhoods, the same spot can contain tumor, stromal, immune, and endothelial signal.

### `results/figures`

Key files:

```text
results/figures/V1_Breast_Cancer_Block_A_Section_1.cluster_spatial.png
results/figures/V1_Breast_Cancer_Block_A_Section_1.top_moran_genes.png
results/figures/V1_Breast_Cancer_Block_A_Section_1.program_scores.png
```

Use these figures to connect molecular results back to tissue structure:

- `cluster_spatial.png`: overlays Leiden tissue-domain clusters on the histology image.
- `top_moran_genes.png`: maps the top spatially variable genes across the tissue.
- `program_scores.png`: maps tumor epithelial, immune, stromal, endothelial, proliferative, and hypoxic marker scores.

These are the most portfolio-friendly outputs because they show that the analysis is spatial, not just expression clustering.

### `results/report`

Key file:

```text
results/report/V1_Breast_Cancer_Block_A_Section_1.report.html
```

The HTML report summarizes the sample, top spatial genes, strongest neighborhood enrichments, and interpretation checklist.

## Biological Interpretation Framework

A useful interpretation path is:

1. Start with QC to confirm that tissue-wide data quality is acceptable.
2. Use cluster markers to assign broad tissue-domain labels.
3. Use spatial plots to check whether clusters map to coherent anatomical regions.
4. Use Moran's I genes to identify spatially restricted molecular programs.
5. Use marker program scores to connect domains to tumor, immune, stromal, endothelial, proliferative, and hypoxic biology.
6. Use neighborhood enrichment to identify spatial interfaces between domains.

Strong conclusions should be phrased at the tissue-domain level:

```text
This region is enriched for stromal and inflammatory markers.
```

Instead of assigning every spot to a single purified cell type, interpret the output as spatially resolved tissue biology:

```text
This region shows a fibroblast/stromal-enriched program.
```

The translational value comes from turning spatial patterns into testable hypotheses. For example:

- Tumor-enriched domains adjacent to stromal domains may suggest tumor-stromal interaction zones.
- Immune-enriched regions near tumor domains may motivate immune infiltration or exclusion analysis.
- Spatially restricted hypoxia or proliferation scores may suggest aggressive tumor niches.
- Genes with high Moran's I may nominate spatial biomarkers for validation with IHC, IF, pathology review, or independent cohorts.

## Why This Project Matters

This project demonstrates an end-to-end computational biology workflow:

- building a reproducible Nextflow pipeline
- working with public spatial omics data
- applying Scanpy and Squidpy to spot-level tissue expression
- generating interpretable outputs for biological review
- connecting spatial molecular patterns to translational hypotheses


## References And Tooling

- [Squidpy documentation](https://squidpy.readthedocs.io/en/stable/)
- [Scanpy spatial tutorial](https://scanpy.readthedocs.io/en/stable/tutorials/spatial/basic-analysis.html)
- [SpatialData documentation](https://spatialdata.scverse.org/en/stable/)
- [10x Genomics public datasets](https://www.10xgenomics.com/datasets)
