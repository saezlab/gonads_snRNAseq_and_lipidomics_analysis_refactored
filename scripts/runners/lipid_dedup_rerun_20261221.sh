#!/bin/bash
# 21 Dec 2026, task 28/30: re-run every lipid-dependent workflow on the deduplicated lipidomes
# (Workflow 49) and the RT-checked crosswalk (Workflow 50), in dependency order. Run inside the
# repository root. Workflows whose default output is
# results/current write in place there; the others write to results/runs/rerun_<step> and are
# copied over their tracked paths after review.
# Usage: [RR_TAG=_1069] lipid_dedup_rerun_20261221.sh STEP
#   RR_TAG (default empty) is appended to every results/runs/rerun_<step> directory and log, so a
#   second pass (22 Dec: the 1,069-lipid matrix after the non-lipids were dropped) writes fresh.
W=$(cd "$(dirname "$0")/../.." && pwd)
cd "$W" || exit 1
# These steps overwrite results under results/current and results/revision_controls, so the
# working tree must be clean: anything they replace can then be recovered with git. Set
# FCGL_FORCE=1 to run anyway. FCGL_RSCRIPT and FCGL_R_LIBS override the R installation.
if [ -z "$FCGL_FORCE" ] && [ -n "$(git -C "$W" status --porcelain -- results 2>/dev/null)" ]; then
  echo "refusing: results/ has uncommitted changes; commit or stash them, or set FCGL_FORCE=1"; exit 3
fi
R=${FCGL_RSCRIPT:-/software/R/4.4.3-GCCcore-14.1.0/bin/Rscript}
export R_LIBS="${FCGL_R_LIBS:-$W/.local/R-library}"
L=results/runs/rerun_logs
mkdir -p $L
step=$1
T=${RR_TAG:-}
run() { local rc; "$@" > $L/$step$T.log 2>&1; rc=$?; echo "$step$T exit=$rc $(date -Is)" >> $L/SUMMARY.txt; return $rc; }
case "$step" in
  wf03) run $R scripts/workflows/03_fcg_lipidomic_analysis.R ;;
  wf06) run $R scripts/workflows/06_structural_analysis.R ;;
  wf08) run $R scripts/workflows/08_variance_analysis.R ;;
  wf18) run $R scripts/workflows/18_fcg_gonad_chromosome.R --output=results/runs/rerun_wf18$T ;;
  wf05) run $R scripts/workflows/05_zonation_analysis.R --output=results/runs/rerun_wf05$T ;;
  wf05_sym) run $R scripts/workflows/05_zonation_analysis.R --output=results/runs/rerun_wf05_sym$T ;;
  wf05_t44) FCG05_ZONATION_THRESHOLD=4.4 run $R scripts/workflows/05_zonation_analysis.R --output=results/runs/rerun_wf05_t44$T ;;
  wf04) run $R scripts/workflows/04_mofa_integration.R ;;
  wf28) run $R scripts/workflows/28_zonation_sex_permutation.R --output=results/runs/rerun_wf28$T ;;
  wf39) run $R scripts/workflows/39_within_sex_gene_lipid_correlations.R --output=results/runs/rerun_wf39$T ;;
  wf39b) run $R scripts/workflows/39b_sex_axis_rank_and_identifiability.R --output=results/runs/rerun_wf39b$T ;;
  wf40) run $R scripts/workflows/40_composition_adjusted_zonation.R --output=results/runs/rerun_wf40$T ;;
  wf43) run $R scripts/workflows/43_mediation_sex_enzyme_lipid.R --output=results/runs/rerun_wf43$T ;;
  wf07g) run $R scripts/workflows/07_validation_experiments.R --global-only --output=results/runs/rerun_wf07g$T ;;
  wf07e) run $R scripts/workflows/07_validation_experiments.R --enzyme-kd-only --output=results/runs/rerun_wf07e$T ;;
  wf07l) run $R scripts/workflows/07_validation_experiments.R --lipid-treatment-only --output=results/runs/rerun_wf07l$T ;;
  wf35) run $R scripts/workflows/35_knockdown_network_cross_scoring.R --output=results/runs/rerun_wf35$T ;;
  wf35b) run $R scripts/workflows/35b_cross_scoring_class_preserving_null.R --output=results/runs/rerun_wf35b$T ;;
  wf36) run $R scripts/workflows/36_shared_transfection_response_lipids.R --output=results/runs/rerun_wf36$T ;;
  wf37) run $R scripts/workflows/37_within_arm_dose_response.R --output=results/runs/rerun_wf37$T ;;
  wf38) run $R scripts/workflows/38_target_expression_gate.R --output=results/runs/rerun_wf38$T ;;
  wf48) run $R scripts/workflows/48_shared_lipid_axis_origin.R --output=results/runs/rerun_wf48$T ;;
  wf07z) run $R scripts/workflows/07_validation_experiments.R --output=results/runs/rerun_wf07z$T --parent=${RR_WF05:-results/runs/rerun_wf05$T}/fcg05/fcg05_checkpoint.rds ;;
  wf07f) run $R scripts/workflows/07_validation_experiments.R --fig3fg-only --output=results/runs/rerun_wf07f$T ;;
  wf11) run $R scripts/workflows/11_cyp2c38_in_vivo_validation.R --output=results/runs/rerun_wf11$T --permutations=1999 --bootstraps=4999 --base-bootstraps=999 --workers=8 ;;
  wf14) run $R scripts/workflows/14_cf453_standalone_figure6.R --output=results/runs/rerun_wf14$T ;;
  wf15) run $R scripts/workflows/15_cf453_diet_impact_figure6.R --output=results/runs/rerun_wf15$T --parent=results/runs/rerun_wf14$T/models.rds ;;
  wf16) run $R scripts/workflows/16_cf453_diet_rewiring_figure6.R --output=results/runs/rerun_wf16$T --parent=results/runs/rerun_wf14$T/models.rds --direct=results/runs/rerun_wf15$T/diet_analysis.rds ;;
  fig6lay) run $R scripts/reports/cf453_figure6a_layouts.R --parent=results/runs/rerun_wf16$T/rewiring_analysis.rds --output=results/runs/rerun_fig6lay$T ;;
  fig6pan) run $R scripts/reports/cf453_manuscript_panels.R --lipids=results/runs/rerun_wf15$T/tables/lipid_results.csv --edges=results/runs/rerun_wf16$T/source_data/Fig6C_network_gain_loss.csv --output=results/runs/rerun_fig6pan$T ;;
  fig6stab) run $R scripts/reports/cf453_gene_lipid_stability.R --output=results/runs/rerun_fig6stab$T ;;
  # Figures 7F, 7H to 7K, S25C and S25D. Missed by the 21 Dec pass and found by the 22 Dec intake audit
  # (gap D): it reads cf453_direct_diet/tables/lipid_results.csv through analysis_current(), so it
  # follows Workflow 15, but it was never re-run after Workflow 15 was.
  fig6sbd) run $R scripts/reports/cf453_sex_bias_by_diet.R --output=results/runs/rerun_fig6sbd$T ;;
  fig6rev) run $R scripts/reports/cf453_revised_figure6.R --full-edges=results/runs/rerun_wf16$T/tables/edges.csv --output=results/runs/rerun_fig6rev$T ;;
  wf33) run $R scripts/workflows/33_gdx_hormone_zonation.R --output=results/runs/rerun_wf33$T ;;
  wf34) run $R scripts/workflows/34_chain_length_cohorts.R --output=results/runs/rerun_wf34$T ;;
  wf19xo) run $R scripts/workflows/19_manuscript_cohort_panels.R --cohort=xo --input=. --output=results/runs/rerun_wf19_xo$T ;;
  wf19s3b) run $R scripts/workflows/19_manuscript_cohort_panels.R --cohort=assays --panels=S3A --input=. --output=results/runs/rerun_wf19_assays_S3A$T ;;
  pnpla3) run $R scripts/reports/pnpla3_ko_lipidomics.R ;;           # writes in place
  csb336fit) run $R scripts/reports/csb336_lipidomics_fit.R ;;        # writes in place
  csb336pre) run $R scripts/reports/csb336_prespecified_readouts.R ;; # writes in place, after csb336fit
  csb336s16a) run $R scripts/reports/csb336_figure_s17b.R ;;          # writes in place, after csb336fit
  mofa_prep) run $R scripts/runners/mofa_prepare_input.R results/runs/mofa_input$T ;;
  *) echo "unknown step $step"; exit 2 ;;
esac
