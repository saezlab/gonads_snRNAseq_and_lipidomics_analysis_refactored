#!/bin/bash
# Type-and-axis re-render, queue 4 (task 21 Dec #7): the four cohorts that were thought
# to be blocked on the absent "3_requested_by_aurelien_20261208" handoff. That handoff is
# not missing - it is archived at misc/records/archive/2026-12-08/handed_to_aurelien_20261208,
# with the same exports/ and large_transfer/ layout the cohorts expect. The few files it
# does not carry are in misc/data (recorded as source-data gaps for task 21 Dec #18).
# Every invocation below was checked with --validate-only on 21 Dec 2026.
cd /omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored || exit 1
R=/software/R/4.4.3-GCCcore-14.1.0/bin/Rscript
W=scripts/workflows/19_manuscript_cohort_panels.R
L=results/runs/typeaxis_20261221_logs
H=../misc/records/archive/2026-12-08/handed_to_aurelien_20261208
S=../misc/data/figure_source_data
P=../misc/data/proteomics/JamesCleland_P4562_QuantUMS_PGlevel1_V1/data_analysis_results_V1
summary=$L/SUMMARY4.txt
echo "queue4 started $(date -Is)" >> "$summary"
go () {  # name output -- command...
  local n=$1 out=$2; shift 3
  if [ -e "$out" ]; then echo "$n SKIP (output exists)" >> "$summary"; return; fi
  echo "$n start $(date -Is)" >> "$summary"
  "$@" > "$L/$n.log" 2>&1
  echo "$n exit=$? $(date -Is) panels=$(find "$out" -name '*.pdf' 2>/dev/null | wc -l)" >> "$summary"
}
go wf19_binding results/runs/typeaxis_binding_20261221 -- \
  $R $W --cohort=binding --input=data/published/E-MTAB-805 \
    --gtf=$S/published/annotation/gencode.vM23.annotation.gtf.gz \
    --chain=data/published/annotation/mm9ToMm10.over.chain.gz \
    --output=results/runs/typeaxis_binding_20261221
go wf19_assignment results/runs/typeaxis_assignment_20261221 -- \
  $R $W --cohort=assignment --input=$H/exports \
    --output=results/runs/typeaxis_assignment_20261221
go wf19_sirna results/runs/typeaxis_sirna_20261221 -- \
  $R $W --cohort=sirna --input=$H \
    --csb334=$S/salmon.merged.gene_counts_length_scaled_csb334.tsv \
    --csb336=$S/salmon.merged.gene_counts_length_scaled_csb336.tsv \
    --output=results/runs/typeaxis_sirna_20261221
go wf19_assays results/runs/typeaxis_assays_20261221 -- \
  $R $W --cohort=assays --input=. \
    --csb334=$S/salmon.merged.gene_counts_length_scaled_csb334.tsv \
    --csb335=$S/salmon.merged.gene_counts_length_scaled_csb335.tsv \
    --csb336=$S/salmon.merged.gene_counts_length_scaled_csb336.tsv \
    --april=../misc/data/primary_heps_rnaseq/20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv \
    --ko-intensities=$P/Full_dataset_V1.csv \
    --ko-limma=$P/Limma_results_V1.csv \
    --fcg=../misc/data/fcg_sci/fcg_pseudobulks.rds \
    --gdx=../misc/data/gdx_sci/gdx_pseudobulks.rds \
    --output=results/runs/typeaxis_assays_20261221
echo "queue4 finished $(date -Is)" >> "$summary"
