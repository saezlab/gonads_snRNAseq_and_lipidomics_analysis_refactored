#!/bin/bash
# Type-and-axis re-render queue (task 21 Dec #7). Sequential: each cohort loads a large
# object, so running them together would contend for memory. Carries on if one fails.
cd /omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored || exit 1
L=results/runs/typeaxis_20261221_logs
H=../misc/data/for_aurelien_20261204
summary=$L/SUMMARY.txt
echo "queue started $(date -Is)" >> "$summary"
run () {  # cohort input
  local c=$1 in=$2 out=results/runs/typeaxis_${1}_20261221
  if [ -d "$out" ]; then echo "$c SKIP (output exists)" >> "$summary"; return; fi
  if [ ! -d "$in" ]; then echo "$c SKIP (missing input $in)" >> "$summary"; return; fi
  echo "$c start $(date -Is)" >> "$summary"
  Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort="$c" --input="$in" --output="$out" > "$L/wf19_$c.log" 2>&1
  echo "$c exit=$? $(date -Is) panels=$(find "$out" -name '*.pdf' 2>/dev/null | wc -l)" >> "$summary"
}
run gdx    "$H/2_gdx_hormone_replacement"
run cf453  "$H/3_cf453_qc"
run p14    "$H/4_p14"
run human  "$H/5_human_snrnaseq"
echo "queue finished $(date -Is)" >> "$summary"
