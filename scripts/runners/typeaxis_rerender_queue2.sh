#!/bin/bash
# Type-and-axis re-render, second queue: producers whose inputs are present (21 Dec #7).
# Sequential, fault-tolerant; each entry records its exit code and panel count.
cd /omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored || exit 1
L=results/runs/typeaxis_20261221_logs
S=$L/SUMMARY2.txt
echo "queue2 started $(date -Is)" >> "$S"
go () {  # name output -- cmd...
  local name=$1 out=$2; shift 3
  if [ -e "$out" ]; then echo "$name SKIP (exists)" >> "$S"; return; fi
  echo "$name start $(date -Is)" >> "$S"
  "$@" > "$L/$name.log" 2>&1
  echo "$name exit=$? $(date -Is) panels=$(find "$out" -name '*.pdf' 2>/dev/null | wc -l)" >> "$S"
}
W=scripts/workflows
go wf19_xo results/runs/typeaxis_xo_20261221 -- \
  Rscript $W/19_manuscript_cohort_panels.R --cohort=xo --output=results/runs/typeaxis_xo_20261221
go wf19_sortedS21D results/runs/typeaxis_sortedS21D_20261221 -- \
  Rscript $W/19_manuscript_cohort_panels.R --cohort=sorted --panels=S21D --output=results/runs/typeaxis_sortedS21D_20261221
go wf19_atlas results/runs/typeaxis_atlas_20261221 -- \
  Rscript $W/19_manuscript_cohort_panels.R --cohort=atlas --input=results/runs/fcg_nucleus_exports_20261209 --output=results/runs/typeaxis_atlas_20261221
go wf19_plasma results/runs/typeaxis_plasma_20261221 -- \
  Rscript $W/19_manuscript_cohort_panels.R --cohort=plasma --input=results/runs/beyene_2020 --output=results/runs/typeaxis_plasma_20261221
go wf19_phenoS17B results/runs/typeaxis_phenoS17B_20261221 -- \
  Rscript $W/19_manuscript_cohort_panels.R --cohort=phenotype --input=. --panels=S17B \
    --organ-weights=data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv \
    --output=results/runs/typeaxis_phenoS17B_20261221
go wf07_enzyme_kd results/runs/typeaxis_wf07_enzkd_20261221 -- \
  Rscript $W/07_validation_experiments.R --enzyme-kd-only --output=results/runs/typeaxis_wf07_enzkd_20261221
go wf07_lipid_treatment results/runs/typeaxis_wf07_ltx_20261221 -- \
  Rscript $W/07_validation_experiments.R --lipid-treatment-only --output=results/runs/typeaxis_wf07_ltx_20261221
go wf26_enzyme_panel results/runs/typeaxis_wf26_20261221 -- \
  Rscript $W/26_enzyme_panel.R --output=results/runs/typeaxis_wf26_20261221
go wf24_maldi results/runs/typeaxis_wf24_maldi_20261221 -- \
  Rscript $W/24_maldi_msi.R --output=results/runs/typeaxis_wf24_maldi_20261221
go wf05_zonation results/runs/typeaxis_wf05_20261221 -- \
  Rscript $W/05_zonation_analysis.R --output=results/runs/typeaxis_wf05_20261221
echo "queue2 finished $(date -Is)" >> "$S"
