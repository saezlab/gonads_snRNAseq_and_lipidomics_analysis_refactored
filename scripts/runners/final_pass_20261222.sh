#!/bin/bash
# 22 Dec 2026: the final pass of the lipid re-run, in dependency order, after Workflow 49 stopped
# borrowing names (6ccb797). Runs every lipid-dependent step with the tag _final and promotes it.
# Usage: final_pass_20261222.sh submit | backup | core | wf05 | mofa | cohorts | cf453 | nets | wf11 | invitro | qa
STEP=$1   # the EXIT trap may run inside a function, where $1 is that function's argument
W=$(cd "$(dirname "$0")/../.." && pwd); cd "$W" || exit 1
# These steps overwrite results under results/current and results/revision_controls, so the
# working tree must be clean: anything they replace can then be recovered with git. Set
# FCGL_FORCE=1 to run anyway. FCGL_RSCRIPT and FCGL_R_LIBS override the R installation.
#
# The check belongs to "submit" ALONE, and only submit. Each step is its own LSF job, and the
# first step to write into results/ makes the tree dirty, so a check repeated per step refuses
# every later step in the chain -- which is what silently happened on 22 Dec 2026: eight of the
# nine jobs printed this refusal, ran nothing, and were still reported "Successfully completed".
# Cleanliness is therefore established once, before anything runs, and the step jobs inherit
# FCGL_FORCE=1 so neither this script nor the inner runner can refuse mid-chain.
if [ "$1" = submit ] && [ -z "$FCGL_FORCE" ] \
   && [ -n "$(git -C "$W" status --porcelain -- results 2>/dev/null)" ]; then
  echo "refusing: results/ has uncommitted changes; commit or stash them, or set FCGL_FORCE=1"; exit 3
fi
export FCGL_FORCE=1
# FP_TAG names the pass, so a later pass writes beside the first instead of into it. It must be
# exported by "submit" AND inherited by every step job, so it is set once here and the step jobs
# read it back: a tag given only to submit would leave the nine step jobs on the default.
T=${FP_TAG:-final}
export FP_TAG=$T RR_TAG=_$T RR_WF05=results/runs/rerun_wf05_$T
 X=results/runs; L=$X/rerun_logs; RUN=scripts/runners/lipid_dedup_rerun_20261221.sh
RS=${FCGL_RSCRIPT:-/software/R/4.4.3-GCCcore-14.1.0/bin/Rscript}; export R_LIBS="${FCGL_R_LIBS:-$W/.local/R-library}"
P="python3 -I scripts/runners/promote_run_20261222.py"
C=results/current; R1=$C/01_gonadal_sex_and_hepatic_lipid_homeostasis; R2=$C/02_gonadal_sex_and_hepatocyte_gene_expression
R3=$C/03_gonadal_sex_biased_regulatory_circuitry; V=$R3/in_vitro_validation; R5=$C/05_sex_polarised_zonation_gene_lipid_interactions
R6=$C/06_western_diet_and_gene_lipid_circuitry; RC=results/revision_controls; FP=results/figure_panels
M=$(cd ../gonads_snRNAseq_and_lipidomics_analysis_refactored && pwd)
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
direct(){ local n=$1 N0; shift; mark; "$@" > $L/${n}_$T.log 2>&1; echo "${n}_$T exit=$? $(date -Is)" >> $L/SUMMARY.txt; ok $n; }
# Every job records its own real exit status, because LSF's report cannot be trusted: on
# 22 Dec 2026 jobs that exited 3 without running a step were logged "Successfully completed".
# JOBS.txt is the record to read when asking whether a pass finished; one line per job.
trap 'rc=$?; mkdir -p "$L" 2>/dev/null; echo "JOB $STEP exit=$rc $(date -Is)" >> "$L/JOBS.txt"' EXIT
case "$1" in
  submit)
    s(){ local n=$1 c=$2 m=$3 w=$4; bsub -q long -n $c -R "span[hosts=1] rusage[mem=${m}G]" -M ${m}G -J fp${T}_$n ${w:+-w "$w"} -o $L/lsf_fp_${T}_$n.txt "$W/scripts/runners/final_pass_20261222.sh $n" || { echo "bsub refused $n"; exit 1; }; }
    s backup 1 8
    s core 2 32 "done(fp${T}_backup)"; s wf05 2 32 "done(fp${T}_backup)"; s mofa 2 48 "done(fp${T}_backup)"; s cohorts 4 48 "done(fp${T}_core) && done(fp${T}_wf05)"; s cf453 4 64 "done(fp${T}_core)"
    s nets 6 64 "done(fp${T}_core) && done(fp${T}_wf05) && done(fp${T}_mofa)"; s wf11 8 64 "done(fp${T}_core) && done(fp${T}_mofa)"
    s invitro 6 64 "done(fp${T}_nets) && done(fp${T}_cohorts)"
    s qa 4 48 "done(fp${T}_cf453) && done(fp${T}_nets)" ;;
  backup)
    B=$X/before_$T\_20261222; [ -e $B ] && { echo "refusing: $B exists"; exit 1; }; mkdir -p $B
    git rev-parse HEAD > $B/HEAD; git ls-files -m > $B/files.txt   # submit needs a clean results/, so HEAD holds what is replaced
    [ -s $B/files.txt ] || { echo "no modified tracked files: git commit $(cat $B/HEAD) is the backup"; exit 0; }
    tar cf $B/modified_results.tar --ignore-failed-read -T $B/files.txt && echo "$(tar tf $B/modified_results.tar | wc -l) modified files saved" ;;
  core) for s in wf03 wf06 wf08 wf18; do go $s; done
    pr wf18 $R2/fcg_gonad_chromosome
    cp $X/rerun_wf18_$T/01_*/panels/FigureS2C.pdf $FP/FigureS2/; cp $X/rerun_wf18_$T/02_*/panels/FigureS6A.pdf $FP/FigureS6/ ;;
  wf05) go wf05; python3 -I scripts/runners/promote_wf05_20261221.py $RR_WF05 || exit 1 ;;
  mofa) # input, the eleven models as jobs of their own, Workflow 04
    go mofa_prep; scripts/runners/mofa_train_20261221.sh $X/mofa_input_$T/MOFA_data.RData $X/mofa_dedup_$T || exit 1
    for i in $(seq 240); do n=$(grep -c 'exit=0' $X/mofa_dedup_$T/logs/SUMMARY.txt 2>/dev/null); [ "${n:-0}" = 11 ] && break
      grep -qE 'exit=[1-9]' $X/mofa_dedup_$T/logs/SUMMARY.txt 2>/dev/null && { echo "MOFA training failed"; exit 1; }; sleep 15; done
    [ "${n:-0}" = 11 ] || { echo "MOFA training not finished in 1 h"; exit 1; }
    cp $X/mofa_dedup_$T/mofa_res_*factor.hdf5 $R3/mofa/RNA/ && go wf04 ;;
  cohorts)
    direct wf19_gdx $RS scripts/workflows/19_manuscript_cohort_panels.R --cohort=gdx --panels=S8D --input=../misc/data/for_aurelien_20261204/2_gdx_hormone_replacement --output=$X/rerun_wf19_gdx_$T
    direct wf19_plasma $RS scripts/workflows/19_manuscript_cohort_panels.R --cohort=plasma --input=$M/results/runs/beyene_2020 --output=$X/rerun_wf19_plasma_$T
    go wf19xo wf19s3b pnpla3 csb336fit; go csb336pre csb336s16a
    Q=$X/rerun_wf19_gdx_$T/02_gonadal_sex_and_hepatocyte_gene_expression; prom $Q $R2; cp $Q/panels/FigureS8D.pdf $FP/FigureS8/
    Q=$X/rerun_wf19_plasma_$T/01_gonadal_sex_and_hepatic_lipid_homeostasis; prom $Q $R1; cp $Q/panels/Figure1[JK].pdf $FP/Figure1/; cp $Q/panels/FigureS3B.pdf $FP/FigureS3/
    Q=$X/rerun_wf19_xo_$T; cp $Q/01_*/supplementary_tables/TableS5.csv $R1/supplementary_tables/; cp $Q/input_sha256.csv $R1/supplementary_tables/TableS5_input_sha256.csv; cp $Q/01_*/panels/FigureS2B.pdf $FP/FigureS2/
    cp $X/rerun_wf19_assays_S3A_$T/01_*/panels/FigureS3A.pdf $FP/FigureS3/
    # Added 22 Dec 2026 (gap B): changed with the Workflow 49 read, not in the first pass. S22C needs
    # --sorted-rna to render; without it the sorted cohort exports S22D (which reads Tables S13 and
    # S14, hence after wf05) and S22E, which is what changed.
    direct wf19_sorted $RS scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --input=. --output=$X/rerun_wf19_sorted_$T
    Q=$X/rerun_wf19_sorted_$T/04_pericentral_and_periportal_hepatocyte_bias; prom $Q $C/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions
    cp $Q/panels/FigureS22[DE].pdf $FP/FigureS22/ ;;
  cf453) for s in wf14 wf15 wf16; do go $s; done; go fig6lay fig6pan
    pr wf14 $R6/cf453_models; pr wf15 $R6/cf453_direct_diet; pr wf16 $R6/cf453_rewiring; pr fig6lay $R6/cf453_layouts; pr fig6pan $R6/cf453_manuscript_panels
    cp $X/rerun_wf16_$T/tables/edges.csv $R6/cf453_rewiring/source_data/cf453_rewiring_edges.csv
    # Figures 7F, 7H to 7K, S25C and S25D read the promoted Workflow 15 table
    go fig6sbd
    pr fig6sbd $R6/cf453_sex_bias_by_diet
    cp $X/rerun_fig6sbd_$T/panels/Figure7[FHIJK].pdf $FP/Figure7/; cp $X/rerun_fig6sbd_$T/panels/FigureS25[CD].pdf $FP/FigureS25/
    go fig6rev ;;   # reads the promoted Workflow 14-16 tables
  cf453_promote) # after a failed fig6rev: promotion and the steps behind it, no refit
    pr wf14 $R6/cf453_models; pr wf15 $R6/cf453_direct_diet; pr wf16 $R6/cf453_rewiring; pr fig6lay $R6/cf453_layouts; pr fig6pan $R6/cf453_manuscript_panels
    cp $X/rerun_wf16_$T/tables/edges.csv $R6/cf453_rewiring/source_data/cf453_rewiring_edges.csv; rm -rf $X/rerun_fig6rev_$T $X/rerun_fig6stab_$T; go fig6rev ;;
  nets) go wf40 wf33 wf39b wf07g
    pr wf40 $RC/task06_composition_adjusted_zonation; pr wf33 $R5/hormone_zonation; pr wf39b $RC/task05b_sex_axis_rank
    pr wf07g $V --map Fig3FG_matched_ULM.csv=fig3fg_matched/Fig3FG_matched_ULM.csv --map Fig3FG_matched_lipids.csv=fig3fg_matched/Fig3FG_matched_lipids.csv --map Fig4F-G_matched.pdf=fig3fg_matched/Fig4F-G_matched.pdf ;;
  wf11) go wf11; pr wf11 $R3/cyp2c38_in_vivo ;;
  invitro) go wf07f wf07z wf07e wf07l wf37 wf43
    pr wf07f $V/fig3fg_matched; prom $X/rerun_wf07z_$T/fcg07 $R5/fcg07; prom $X/rerun_wf07z_$T/fcg07/structural_consistency $V/structural_consistency
    S=consistency_structural_regression_summary.csv; stack $X/rerun_wf07g_$T/structural_consistency/$S $X/rerun_wf07z_$T/fcg07/structural_consistency/$S $V/structural_consistency/$S
    pr wf07e $V/enzyme_knockdown; pr wf07l $V/lipid_treatment; pr wf37 $RC/task03_within_arm_dose_response; pr wf43 $RC/task09_mediation
    go wf36 wf39 wf35; pr wf35 $RC/task01_knockdown_cross_scoring; pr wf36 $RC/task02_shared_transfection_response; pr wf39 $RC/task05_within_sex_correlations
    go wf38 wf35b; pr wf38 $RC/task04_target_expression_gate; pr wf35b $RC/task01_knockdown_cross_scoring
    go wf48; pr wf48 $RC/task48_shared_lipid_axis
    # Figure S17D, last: it reads Tables S13 and S14, the MOFA networks, fig3fg_matched and task04
    direct wf19_sirna $RS scripts/workflows/19_manuscript_cohort_panels.R --cohort=sirna --input=. --output=$X/rerun_wf19_sirna_$T
    Q=$X/rerun_wf19_sirna_$T/03_gonadal_sex_biased_regulatory_circuitry; prom $Q $R3
    cp $Q/panels/FigureS17D.pdf $FP/FigureS17/ ;;
  qa) go fig6stab; pr fig6stab $R6/cf453_gene_lipid_stability
    direct qa15 $RS tests/qa_cf453_diet_impact.R $X/rerun_wf15_$T/diet_analysis.rds $X/rerun_wf15_$T/QA/independent_actual &
    direct qa16 $RS tests/qa_cf453_diet_rewiring.R $X/rerun_wf16_$T/rewiring_analysis.rds $X/rerun_wf16_$T/QA/independent_actual & wait; ok qa15; ok qa16
    for p in 15:cf453_direct_diet 16:cf453_rewiring; do cp $X/rerun_wf${p%%:*}_$T/QA/independent_actual/independent_checks.csv $R6/${p##*:}/QA/independent_actual/; done ;;
  *) echo "unknown step $1"; exit 2 ;;
esac
