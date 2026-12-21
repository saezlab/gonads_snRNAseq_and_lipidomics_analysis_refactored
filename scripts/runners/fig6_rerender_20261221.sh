#!/bin/bash
# Task 6 / task 7: re-render the Figure 6 chain so its panels pick up the 7-9 pt
# type rules and the 0.2 pt axis hook. 14 -> 15 -> 16 -> layouts -> manuscript panels.
cd /omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored || exit 1
R=/software/R/4.4.3-GCCcore-14.1.0/bin/Rscript
B=results/runs/fig6_20261221
L=$B/logs; mkdir -p "$L"
S=$L/SUMMARY.txt; echo "fig6 chain started $(date -Is)" >> "$S"
step () { local n=$1; shift; echo "$n start $(date -Is)" >> "$S"; "$@" > "$L/$n.log" 2>&1; local e=$?; echo "$n exit=$e $(date -Is)" >> "$S"; [ $e -ne 0 ] && echo "ABORT at $n" >> "$S" && exit $e; return 0; }
step wf14 $R scripts/workflows/14_cf453_standalone_figure6.R --models-only --output=$B/diet_models
step wf15 $R scripts/workflows/15_cf453_diet_impact_figure6.R --models-only --parent=$B/diet_models/models.rds --output=$B/diet_direct
step wf16 $R scripts/workflows/16_cf453_diet_rewiring_figure6.R --parent=$B/diet_models/models.rds --direct=$B/diet_direct/diet_analysis.rds --output=$B/diet_rewiring
step layouts $R scripts/reports/cf453_figure6a_layouts.R --parent=$B/diet_rewiring/rewiring_analysis.rds --output=$B/diet_layouts
step panels $R scripts/reports/cf453_manuscript_panels.R --lipids=$B/diet_direct/tables/lipid_results.csv --edges=$B/diet_rewiring/source_data/Fig6C_network_gain_loss.csv --output=$B/figure6_manuscript
echo "fig6 chain finished $(date -Is) panels=$(find $B -name '*.pdf' | wc -l)" >> "$S"
