#!/bin/bash
# Type-and-axis re-render, queue 3 (task 21 Dec #7): the four cohorts that failed in
# queues 1-2. None was missing data; each needed the right input path or --KEY=PATH
# override, all verified with --validate-only on 21 Dec 2026.
#   atlas     markers file is tracked as data/cohorts/fcg/FigS4H_celltype_markers.csv
#             (byte-identical to FigS5C_celltype_markers.csv in the 9 Dec export dir).
#   phenotype --input=. cannot find the omics key; give it explicitly.
#   cf453     the reprocessed/ nuclei and zonation scores are in data/cohorts/cf453,
#             not in the for_aurelien_20261204 handoff.
#   p14       the three pseudobulk objects are off-repo under ../misc/data/*_sci/
#             (recorded as a source-data gap for task 21 Dec #18).
cd /omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored || exit 1
R=/software/R/4.4.3-GCCcore-14.1.0/bin/Rscript
W=scripts/workflows/19_manuscript_cohort_panels.R
L=results/runs/typeaxis_20261221_logs
summary=$L/SUMMARY3.txt
echo "queue3 started $(date -Is)" >> "$summary"
go () {  # name output -- command...
  local n=$1 out=$2; shift 3
  if [ -e "$out" ]; then echo "$n SKIP (output exists)" >> "$summary"; return; fi
  echo "$n start $(date -Is)" >> "$summary"
  "$@" > "$L/$n.log" 2>&1
  echo "$n exit=$? $(date -Is) panels=$(find "$out" -name '*.pdf' 2>/dev/null | wc -l)" >> "$summary"
}
go wf19_atlas2 results/runs/typeaxis_atlas2_20261221 -- \
  $R $W --cohort=atlas --input=results/runs/fcg_nucleus_exports_20261209 \
    --markers=data/cohorts/fcg/FigS4H_celltype_markers.csv \
    --output=results/runs/typeaxis_atlas2_20261221
go wf19_phenoS17B2 results/runs/typeaxis_phenoS17B2_20261221 -- \
  $R $W --cohort=phenotype --input=. --panels=S17B \
    --organ-weights=data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv \
    --omics-key=data/proteomics/cyp2c38ko/P4562_sample_key_csb327.csv \
    --output=results/runs/typeaxis_phenoS17B2_20261221
go wf19_cf4532 results/runs/typeaxis_cf4532_20261221 -- \
  $R $W --cohort=cf453 --input=data/cohorts/cf453 \
    --output=results/runs/typeaxis_cf4532_20261221
go wf19_p142 results/runs/typeaxis_p142_20261221 -- \
  $R $W --cohort=p14 --input=. \
    --p14=../misc/data/p14_sci/p14_pseudobulks.rds \
    --fcg=../misc/data/fcg_sci/fcg_pseudobulks.rds \
    --gdx=../misc/data/gdx_sci/gdx_pseudobulks.rds \
    --output=results/runs/typeaxis_p142_20261221
echo "queue3 finished $(date -Is)" >> "$summary"
