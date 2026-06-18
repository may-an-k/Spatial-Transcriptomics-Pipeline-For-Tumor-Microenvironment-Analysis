nextflow.enable.dsl = 2

workflow {
  if (!params.visium_dir) {
    error "Please provide --visium_dir pointing to a Space Ranger outs directory."
  }

  Channel
    .of([params.sample_id, file(params.visium_dir)])
    .set { sample_ch }

  qc_ch = RUN_QC(sample_ch)
  preprocessed_ch = PREPROCESS(qc_ch)
  spatial_ch = SPATIAL_STATS(preprocessed_ch)
  annotated_ch = ANNOTATE(preprocessed_ch)
  PLOT_SPATIAL(spatial_ch.combine(annotated_ch))
  BUILD_REPORT(spatial_ch.combine(annotated_ch))
}

process RUN_QC {
  tag "$sample_id"
  publishDir "${params.outdir}/qc", mode: "copy"

  input:
  tuple val(sample_id), path(visium_dir)

  output:
  tuple val(sample_id), path("${sample_id}.qc.h5ad"), path("${sample_id}.qc_metrics.json")

  script:
  """
  python ${projectDir}/scripts/run_qc.py \
    --sample-id ${sample_id} \
    --visium-dir ${visium_dir} \
    --min-counts ${params.min_counts} \
    --min-genes ${params.min_genes} \
    --max-mito-pct ${params.max_mito_pct} \
    --output-h5ad ${sample_id}.qc.h5ad \
    --output-json ${sample_id}.qc_metrics.json
  """
}

process PREPROCESS {
  tag "$sample_id"
  publishDir "${params.outdir}/preprocessed", mode: "copy"

  input:
  tuple val(sample_id), path(qc_h5ad), path(qc_json)

  output:
  tuple val(sample_id), path("${sample_id}.processed.h5ad"), path("${sample_id}.markers.csv")

  script:
  """
  python ${projectDir}/scripts/preprocess.py \
    --sample-id ${sample_id} \
    --input-h5ad ${qc_h5ad} \
    --n-top-genes ${params.n_top_genes} \
    --resolution ${params.resolution} \
    --output-h5ad ${sample_id}.processed.h5ad \
    --markers-csv ${sample_id}.markers.csv
  """
}

process SPATIAL_STATS {
  tag "$sample_id"
  publishDir "${params.outdir}/spatial", mode: "copy"

  input:
  tuple val(sample_id), path(processed_h5ad), path(markers_csv)

  output:
  tuple val(sample_id), path(processed_h5ad), path("${sample_id}.spatial_genes.csv"), path("${sample_id}.neighborhood_enrichment.csv")

  script:
  """
  python ${projectDir}/scripts/spatial_stats.py \
    --sample-id ${sample_id} \
    --input-h5ad ${processed_h5ad} \
    --spatial-genes-csv ${sample_id}.spatial_genes.csv \
    --neighborhood-csv ${sample_id}.neighborhood_enrichment.csv
  """
}

process ANNOTATE {
  tag "$sample_id"
  publishDir "${params.outdir}/annotation", mode: "copy"

  input:
  tuple val(sample_id), path(processed_h5ad), path(markers_csv)

  output:
  tuple val(sample_id), path("${sample_id}.annotated.h5ad"), path("${sample_id}.program_scores.csv")

  script:
  """
  python ${projectDir}/scripts/deconvolution.py \
    --sample-id ${sample_id} \
    --input-h5ad ${processed_h5ad} \
    --output-h5ad ${sample_id}.annotated.h5ad \
    --program-scores-csv ${sample_id}.program_scores.csv
  """
}

process BUILD_REPORT {
  tag "$sample_id"
  publishDir "${params.outdir}/report", mode: "copy"

  input:
  tuple val(sample_id), path(processed_h5ad), path(spatial_genes_csv), path(neighborhood_csv), val(sample_id_2), path(annotated_h5ad), path(program_scores_csv)

  output:
  path "${sample_id}.report.html"

  script:
  """
  python ${projectDir}/scripts/build_report.py \
    --sample-id ${sample_id} \
    --processed-h5ad ${processed_h5ad} \
    --spatial-genes-csv ${spatial_genes_csv} \
    --neighborhood-csv ${neighborhood_csv} \
    --program-scores-csv ${program_scores_csv} \
    --output-html ${sample_id}.report.html
  """
}

process PLOT_SPATIAL {
  tag "$sample_id"
  publishDir "${params.outdir}/figures", mode: "copy"

  input:
  tuple val(sample_id), path(processed_h5ad), path(spatial_genes_csv), path(neighborhood_csv), val(sample_id_2), path(annotated_h5ad), path(program_scores_csv)

  output:
  path "${sample_id}.cluster_spatial.png"
  path "${sample_id}.top_moran_genes.png"
  path "${sample_id}.program_scores.png"

  script:
  def spot_size_arg = params.spot_size == null ? "" : "--spot-size ${params.spot_size}"
  """
  python ${projectDir}/scripts/plot_spatial.py \
    --sample-id ${sample_id} \
    --processed-h5ad ${processed_h5ad} \
    --annotated-h5ad ${annotated_h5ad} \
    --spatial-genes-csv ${spatial_genes_csv} \
    --outdir . \
    --top-spatial-genes ${params.top_spatial_genes} \
    --figure-dpi ${params.figure_dpi} \
    ${spot_size_arg}
  """
}
