#!/bin/bash
# 21 Dec 2026, task 28 (lipid deduplication), Figure 1 first. Workflow 03 three ways:
#   parity   tracked inputs, released settings       -> must reproduce results/current
#   dedup    deduplicated FCG matrix + GDX table      -> the effect of deduplication alone
#   dedup_log2  as dedup, GDX intensities log2-transformed before limma (fixes the
#            untransformed GDX fit behind the Figure 1C gonadectomy axis)
# Usage: fig1_dedup_20261221.sh MODE [RUN_DIR]   (then Workflow 06 on the same root)
cd /omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored || exit 1
R=/software/R/4.4.3-GCCcore-14.1.0/bin/Rscript
B=${2:-results/runs/fig1_dedup_20261221}
mode=$1
case "$mode" in
  parity)     extra=(--lipids=data/metabolomics/Lipid_data_file_JPC_cleaned.csv --gdx-lipids=data/metabolomics/lipidomics_gdxhr.csv --gdx-untransformed) ;;
  dedup)      extra=(--lipids=data/lipidomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv --gdx-lipids=data/lipidomics/gdx_hormone_csb177/gdx_hormone_csb177_lipids.csv) ;;
  dedup_log2) extra=(--lipids=data/lipidomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv --gdx-lipids=data/lipidomics/gdx_hormone_csb177/gdx_hormone_csb177_lipids.csv --gdx-log2) ;;
  *) echo "unknown mode $mode"; exit 2 ;;
esac
mkdir -p $B/logs
$R scripts/workflows/03_fcg_lipidomic_analysis.R --output=$B/$mode "${extra[@]}" > $B/logs/wf03_$mode.log 2>&1
echo "wf03 $mode exit=$? $(date -Is)" >> $B/logs/SUMMARY.txt
$R scripts/workflows/06_structural_analysis.R --root=$B/$mode > $B/logs/wf06_$mode.log 2>&1
echo "wf06 $mode exit=$? $(date -Is)" >> $B/logs/SUMMARY.txt
