#!/bin/bash
# 22 Dec 2026: the zonation threshold is 4.4. Promotes the Workflow 05/07 run at 4.4 on the final
# lipid table and repeats every analysis that reads its gene lists (Table S13) or networks (S14).
W=$(cd "$(dirname "$0")/../.." && pwd); cd "$W" || exit 1
# These steps overwrite results under results/current and results/revision_controls, so the
# working tree must be clean: anything they replace can then be recovered with git. Set
# FCGL_FORCE=1 to run anyway. FCGL_RSCRIPT and FCGL_R_LIBS override the R installation.
if [ -z "$FCGL_FORCE" ] && [ -n "$(git -C "$W" status --porcelain -- results 2>/dev/null)" ]; then
  echo "refusing: results/ has uncommitted changes; commit or stash them, or set FCGL_FORCE=1"; exit 3
fi
T=t44; export RR_TAG=_$T RR_WF05=results/runs/rerun_wf05_t44_1069; X=results/runs; L=$X/rerun_logs; RUN=scripts/runners/lipid_dedup_rerun_20261221.sh
RS=${FCGL_RSCRIPT:-/software/R/4.4.3-GCCcore-14.1.0/bin/Rscript}; export R_LIBS="${FCGL_R_LIBS:-$W/.local/R-library}"; P="python3 -I scripts/runners/promote_run_20261222.py"
C=results/current; V=$C/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation; R4=$C/04_pericentral_and_periportal_hepatocyte_bias; R5=$C/05_sex_polarised_zonation_gene_lipid_interactions; R6=$C/06_western_diet_and_gene_lipid_circuitry; RC=results/revision_controls
# SUMMARY.txt is appended to by every pass, so ok() reads only the lines added since mark():
# otherwise a step that died before writing its line would be passed on an older exit=0.
mark(){ N0=$(cat $L/SUMMARY.txt 2>/dev/null | wc -l); }
ok(){ tail -n +$((N0 + 1)) $L/SUMMARY.txt 2>/dev/null | grep "^$1_$T exit=" | tail -1 | grep -q 'exit=0' || { echo "FAILED $1"; exit 1; }; }
go(){ local s; mark; for s in "$@"; do $RUN $s & done; wait; for s in "$@"; do ok $s; done; }
# promote; a refusal stops the step (piping into "head" hid the exit status)
prom(){ local o; o=$($P "$@") || { echo "PROMOTION FAILED: $*"; exit 1; }; head -1 <<< "$o"; }
pr(){ echo "$1 -> $2"; prom $X/rerun_$1_$T "$2" "${@:3}"; }
cp(){ command cp "$@" || { echo "COPY FAILED: $*"; exit 1; }; }   # every copy below must succeed
# one summary table = file 1 + the rows of file 2, written only once both have been read
stack(){ local t; t=$(mktemp) && cat "$1" > "$t" && tail -n +2 "$2" >> "$t" || { echo "STACK FAILED: $*"; exit 1; }; cat "$t" > "$3" || exit 1; rm -f "$t"; }
if [ "${1:-all}" != resume ]; then  # "resume" continues after the promotion, from Workflow 40
python3 -I scripts/runners/promote_wf05_20261221.py $RR_WF05 || exit 1
Z=$X/rerun_wf07z_t44_1069/fcg07; prom $Z $R5/fcg07; prom $Z/structural_consistency $V/structural_consistency
S=consistency_structural_regression_summary.csv; stack $X/rerun_wf07g_final/structural_consistency/$S $Z/structural_consistency/$S $V/structural_consistency/$S
cp $R5/fcg07/Mtmr11_male_PP_prespecified_source.csv $R5/supplementary_tables/TableS15_Mtmr11_male_PP_matched_lipid_source.csv
fi
go wf40 wf33 wf39b wf39; pr wf40 $RC/task06_composition_adjusted_zonation; pr wf33 $R5/hormone_zonation; pr wf39b $RC/task05b_sex_axis_rank; pr wf39 $RC/task05_within_sex_correlations
go wf36 wf35 fig6stab; pr wf35 $RC/task01_knockdown_cross_scoring; pr wf36 $RC/task02_shared_transfection_response; pr fig6stab $R6/cf453_gene_lipid_stability
go wf38 wf35b; pr wf38 $RC/task04_target_expression_gate; pr wf35b $RC/task01_knockdown_cross_scoring
go wf48; pr wf48 $RC/task48_shared_lipid_axis
TAR=../misc/data/spatial_sorting_metabolomics/20261106_Lipidomics_Hepatocytes_Exp1.tar
$RS scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S21D --sorted-lipids=$TAR --output=$X/rerun_wf19_s21d_$T > $L/s21d_$T.log 2>&1; echo "s21d_$T exit=$? $(date -Is)" >> $L/SUMMARY.txt; ok s21d
cp $X/rerun_wf19_s21d_$T/04_*/source_data/*.csv $R4/sorted_fractions/source_data/; cp $X/rerun_wf19_s21d_$T/04_*/panels/FigureS21D.pdf results/figure_panels/FigureS21/
python3 scripts/core/sorted_hepatocytes/tier4_inferred_vs_sorted_zone_association.py $TAR . $X/tier4_$T > $L/tier4_$T.log 2>&1; echo "tier4_$T exit=$? $(date -Is)" >> $L/SUMMARY.txt; ok tier4
prom $X/tier4_$T $R5/sorted_zone_association
echo ALLDONE
