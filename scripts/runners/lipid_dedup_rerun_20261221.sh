#!/bin/bash
# 21 Dec 2026, task 28/30: re-run every lipid-dependent workflow on the deduplicated lipidomes
# (Workflow 49) and the RT-checked crosswalk (Workflow 50), in dependency order. Run inside the
# re-run worktree (branch james/lipid-dedup-rerun). Workflows whose default output is
# results/current write in place there; the others write to results/runs/rerun_<step> and are
# copied over their tracked paths after review.
# Usage: lipid_dedup_rerun_20261221.sh STEP
W=$(cd "$(dirname "$0")/../.." && pwd)
cd "$W" || exit 1
case "$W" in */gonads_rerun_lipid_dedup) ;; *) echo "refusing: not the re-run worktree ($W)"; exit 3 ;; esac
R=/software/R/4.4.3-GCCcore-14.1.0/bin/Rscript
export R_LIBS="$W/.local/R-library"
L=results/runs/rerun_logs
mkdir -p $L
step=$1
run() { "$@" > $L/$step.log 2>&1; echo "$step exit=$? $(date -Is)" >> $L/SUMMARY.txt; }
case "$step" in
  wf03) run $R scripts/workflows/03_fcg_lipidomic_analysis.R ;;
  wf06) run $R scripts/workflows/06_structural_analysis.R ;;
  wf08) run $R scripts/workflows/08_variance_analysis.R ;;
  wf18) run $R scripts/workflows/18_fcg_gonad_chromosome.R --output=results/runs/rerun_wf18 ;;
  wf05) run $R scripts/workflows/05_zonation_analysis.R --output=results/runs/rerun_wf05 ;;
  wf05_sym) run $R scripts/workflows/05_zonation_analysis.R --output=results/runs/rerun_wf05_sym ;;
  wf05_t44) FCG05_ZONATION_THRESHOLD=4.4 run $R scripts/workflows/05_zonation_analysis.R --output=results/runs/rerun_wf05_t44 ;;
  wf04) run $R scripts/workflows/04_mofa_integration.R ;;
  wf28) run $R scripts/workflows/28_zonation_sex_permutation.R --output=results/runs/rerun_wf28 --threshold=4.7 ;;
  wf39) run $R scripts/workflows/39_within_sex_gene_lipid_correlations.R --output=results/runs/rerun_wf39 ;;
  wf39b) run $R scripts/workflows/39b_sex_axis_rank_and_identifiability.R --output=results/runs/rerun_wf39b ;;
  wf40) run $R scripts/workflows/40_composition_adjusted_zonation.R --output=results/runs/rerun_wf40 ;;
  wf43) run $R scripts/workflows/43_mediation_sex_enzyme_lipid.R --output=results/runs/rerun_wf43 ;;
  *) echo "unknown step $step"; exit 2 ;;
esac
