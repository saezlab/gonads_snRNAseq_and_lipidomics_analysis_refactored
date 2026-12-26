#!/bin/bash
# 23 Dec 2026. One command for the question "is anything on the shelf no longer what the
# code and inputs produce?", and one command for fixing it.
#
#   rebuild_and_verify_20261223.sh verify [STEP ...]   re-run into results/runs/verify_<date>/
#                                                      and report every promoted file that differs.
#                                                      Writes NOTHING outside that folder.
#   rebuild_and_verify_20261223.sh submit [STEP ...]   the same steps as LSF jobs (verify mode).
#   rebuild_and_verify_20261223.sh steps               list the steps and what each covers.
#
# Promotion is deliberately NOT part of this script: final_pass_20261222.sh promotes, this one
# only tells the truth about what is stale. Re-running and comparing bytes is the only check that
# cannot be fooled -- a date-based one both misses real staleness (a result promoted after an
# unrelated commit looks fresh) and invents it (a comment changed in the script), which is why
# this does the work rather than reading timestamps.
#
# Two kinds of difference are reported separately, because only the first matters scientifically:
#   CHANGED   a tracked number, table or panel differs
#   RUNRECORD only session info, a recorded path or a date differs (every re-run moves these)
#
# c22, valgenes and wf47 write into the checkout whatever --output says (c22 and valgenes have
# no such flag; wf47's --output moves its own results but not the tracked data/published slices).
# They need a clean working tree: the script keeps what they wrote in the run folder, then
# restores every tracked file.
W=$(cd "$(dirname "$0")/../.." && pwd); cd "$W" || exit 1
RS=${FCGL_RSCRIPT:-/software/R/4.4.3-GCCcore-14.1.0/bin/Rscript}
export R_LIBS="${FCGL_R_LIBS:-$W/.local/R-library}"
T=${VERIFY_TAG:-$(date +%Y%m%d)}
O=results/runs/verify_$T; L=$O/logs; RUN=scripts/runners/lipid_dedup_rerun_20261221.sh
C=results/current; R3=$C/03_gonadal_sex_biased_regulatory_circuitry; V=$R3/in_vitro_validation
R5=$C/05_sex_polarised_zonation_gene_lipid_interactions; R6=$C/06_western_diet_and_gene_lipid_circuitry
RC=results/revision_controls

# Every step: NAME | what it re-runs | the promoted folder its output is compared against.
# The steps final_pass_20261222.sh never ran are marked (gap): those are where the 21-23 December
# audits found stale promoted files, and they are the reason this script exists.
steps() { cat <<'EOF'
  wf28      28_zonation_sex_permutation.R              -> 05_*/zonation_sex_permutation        (gap)
  wf32      32_derived_statistics.R                    -> derived manuscript statistics        (gap)
  wf34      34_chain_length_cohorts.R                  -> 01_*/chain_length_cohorts            (gap)
  c22       reports/c22_ceramide_chain_specificity.R   -> 03_*/in_vitro_validation/chain_specificity (gap)
  anchor    reports/cf453_anchor_persistence.R         -> 06_*/anchor_persistence              (gap)
  valgenes  figures/figure_6.R (validated genes)       -> 06_*/fig6_validated_genes            (gap)
  wf47      47_human_fig6_support.R                    -> revision_controls/task14_human_fig6  (gap)
  wf19c453  19_manuscript_cohort_panels.R --cohort=cf453 -> 06_* panels S25A, 6B, 6C, 6E       (gap)
  reproc    reports/cf453_reprocessing_comparison.R    -> 06_*/cf453_reprocessing   (gap, needs FCGL_REPROC_RUNS)
  wf35      35_knockdown_network_cross_scoring.R       -> revision_controls/task01
  wf36      36_shared_transfection_response_lipids.R   -> revision_controls/task02
  wf38      38_target_expression_gate.R                -> revision_controls/task04
  wf48      48_shared_lipid_axis_origin.R              -> revision_controls/task48
  wf07e     07_validation_experiments.R --enzyme-kd-only -> 03_*/enzyme_knockdown
  fig6stab  reports/cf453_gene_lipid_stability.R       -> 06_*/cf453_gene_lipid_stability
  fig6rev   reports/cf453_revised_figure6.R            -> 06_* Figure 7F/7H
EOF
}
ALL="wf28 wf32 wf34 c22 anchor valgenes wf47 wf19c453 reproc wf35 wf36 wf38 wf48 wf07e fig6stab fig6rev"

# Each step writes into $O/<step> and names the promoted folder to compare with.
run_step() {
  local s=$1 out=$O/$1 rc; mkdir -p "$L"
  # wf28, anchor, wf19c453, fig6stab and fig6rev all refuse a destination that already exists,
  # so the step's own folder is left for the script to create.
  rmdir "$out" 2>/dev/null
  case "$s" in
    wf28)     $RS scripts/workflows/28_zonation_sex_permutation.R --output="$out" ;;
    wf32)     $RS scripts/workflows/32_derived_statistics.R --output="$out" ;;
    wf34)     $RS scripts/workflows/34_chain_length_cohorts.R --output="$out" ;;
    c22)      $RS scripts/reports/c22_ceramide_chain_specificity.R --output="$out" ;;
    anchor)   $RS scripts/reports/cf453_anchor_persistence.R --output="$out" ;;
    valgenes) $RS scripts/figures/figure_6.R --section=validated_genes --output="$out" ;;
    # --prep-dir is where 47 READS the flattened GSE202379 tables, not where it writes;
    # pointing it at the empty run folder stopped stage=slice. The default prep dir is
    # right, and the step stays in-place so the comparison below sees everything it
    # rewrites, the data/published slices included. (47 now also takes --output=DIR, which
    # moves its own results but not that slice.)
    wf47)     $RS scripts/workflows/47_human_fig6_support.R --stage=all ;;
    wf19c453) $RS scripts/workflows/19_manuscript_cohort_panels.R --cohort=cf453 \
                 --input=data/cohorts/cf453 --output="$out" ;;
    reproc)   # Needs NAME=RUN_DIR for each nucleus set: directories holding fresh Workflow 14,
              # 15 and 16 output as models/models.rds, direct/diet_analysis.rds and rewiring/.
              # FCGL_REPROC_RUNS supplies them, e.g. "rebuilt=/path/to/run rerun=/path/to/run".
              if [ -z "${FCGL_REPROC_RUNS:-}" ]; then
                echo "reproc needs FCGL_REPROC_RUNS=\"name=dir [name=dir]\"; the reprocessed-nuclei"
                echo "runs behind results/current/06_*/cf453_reprocessing are not in the repository,"
                echo "so this comparison cannot be re-run until they are rebuilt (see"
                echo "docs/workflow_plans/00d_wdsd_zonation_preprocessing.md, Independent reprocessing)."
                return 4
              fi
              $RS scripts/reports/cf453_reprocessing_comparison.R --output="$out" $FCGL_REPROC_RUNS ;;
    wf35)     $RS scripts/workflows/35_knockdown_network_cross_scoring.R --output="$out" ;;
    wf36)     $RS scripts/workflows/36_shared_transfection_response_lipids.R --output="$out" ;;
    wf38)     $RS scripts/workflows/38_target_expression_gate.R --output="$out" ;;
    wf48)     $RS scripts/workflows/48_shared_lipid_axis_origin.R --output="$out" ;;
    wf07e)    $RS scripts/workflows/07_validation_experiments.R --enzyme-kd-only --output="$out" ;;
    fig6stab) $RS scripts/reports/cf453_gene_lipid_stability.R --output="$out" ;;
    fig6rev)  $RS scripts/reports/cf453_revised_figure6.R \
                 --full-edges=$R6/cf453_rewiring/source_data/cf453_rewiring_edges.csv --output="$out" ;;
    *) echo "unknown step $s"; return 2 ;;
  esac
}

# One or more PREFIX=DESTINATION rules per step. PREFIX is a path inside the run folder ("." for
# all of it); DESTINATION is the promoted folder its files are compared with. A step with no rule
# writes nothing that is promoted, and the comparison says so instead of passing vacuously.
dest_of() {
  case "$1" in
    wf28) echo ".=$R5/zonation_sex_permutation" ;;
    wf32) echo ".=$C/01_gonadal_sex_and_hepatic_lipid_homeostasis/derived_statistics" ;;
    wf34) echo "" ;;                                  # analysis-only: nothing of it is promoted
    c22)  echo ".=$V/chain_specificity" ;;
    anchor) echo ".=$R6/anchor_persistence" ;;
    valgenes) echo ".=$R6/fig6_validated_genes" ;;
    wf47) echo ".=$RC/task14_human_fig6" ;;
    wf19c453) echo "06_western_diet_and_gene_lipid_circuitry/source_data=$R6/cf453_phenotype/source_data" \
                   "06_western_diet_and_gene_lipid_circuitry/panels/FigureS25A.pdf=results/figure_panels/FigureS25" \
                   "06_western_diet_and_gene_lipid_circuitry/panels=results/figure_panels/Figure7" ;;
    reproc) echo ".=$R6/cf453_reprocessing" ;;
    wf35) echo ".=$RC/task01_knockdown_cross_scoring" ;;
    wf36) echo ".=$RC/task02_shared_transfection_response" ;;
    wf38) echo ".=$RC/task04_target_expression_gate" ;;
    wf48) echo ".=$RC/task48_shared_lipid_axis" ;;
    wf07e) echo ".=$V/enzyme_knockdown" ;;
    fig6stab) echo ".=$R6/cf453_gene_lipid_stability" ;;
    fig6rev) echo "panels=results/figure_panels/Figure7" ;;   # source_data/ is not promoted
  esac
}

# Three steps ignore --output and write into the repo itself: c22 has no output flag,
# valgenes (figure_6.R) has no argument parsing at all and writes its validated-gene tables
# into results/current/06_*/fig6_validated_genes (its panels go to the local, non-repository
# panel folder named by FCGL_ROOT, which this comparison therefore does not see), and
# 47_human_fig6_support.R writes the data/published/GSE202379 and data/published/ST000915 slices into the repository
# whatever --output says. Verifying them still must
# not promote anything, so git is the safety net: the tree has to be clean, everything the step
# writes is copied into the run folder, and the checkout is then put back exactly as it was.
IN_PLACE="c22 valgenes wf47"
in_place() { case " $IN_PLACE " in *" $1 "*) return 0 ;; esac; return 1; }

# Run an in-place step, keep what it wrote, restore the checkout. The comparison that follows is
# then "what the code produces today" against "what is committed", which is the same question the
# other steps ask of their promoted folder.
guarded_step() {
  local s=$1 keep=$O/$1/_inplace rc before=$L/$1.untracked_before stamp=$L/$1.stamp
  # Figure scripts resolve their output folders through FCGL_ROOT, which points OUTSIDE the
  # repository (../misc/data by default): figure_panels, but also supp_figures and
  # figure_source_data. git cannot restore what it does not track, so a verify run would quietly
  # overwrite the shared build area. The step gets a shadow root instead.
  #
  # Symlinking each top-level entry is NOT enough, and that mistake cost 55 overwritten files in
  # ../misc/data on 23 December 2026: a write through a symlinked DIRECTORY lands on the real
  # target. The shadow therefore mirrors the whole tree with real directories and symlinks only at
  # the leaves (cp -as), and the directories the scripts write into are real copies, so a write
  # creates or replaces a file inside the shadow and never reaches the original.
  local shadow="" real="${FCGL_ROOT:-$(cd "$W/../misc/data" 2>/dev/null && pwd)}" rstamp=$L/$1.rootstamp
  if in_place "$s" && [ -d "$real" ]; then
    shadow=$O/$1/_fcgl_root; rm -rf "$shadow"; mkdir -p "$shadow"
    cp -as "$real/." "$shadow/" 2>/dev/null || true
    local w; for w in figure_panels supp_figures figure_source_data; do
      rm -rf "${shadow:?}/$w"
      [ -e "$real/$w" ] && cp -a "$real/$w" "$shadow/$w" || mkdir -p "$shadow/$w"
    done
    export FCGL_ROOT="$shadow"
    touch "$rstamp"; sleep 1
  fi
  git ls-files --others --exclude-standard | sort > "$before"
  touch "$stamp"; sleep 1
  run_step "$s"; rc=$?
  mkdir -p "$keep"
  # Everything the step touched, not only what git calls modified: a file rewritten with the
  # same bytes still has to be counted, or the comparison passes without having compared it.
  find . -type f -newer "$stamp" -not -path './.git/*' -not -path './results/runs/*' \
       -not -path './.local/*' -not -path './miscellaneous/local/*' -print0 |
  while IFS= read -r -d '' f; do
    f=${f#./}; mkdir -p "$keep/$(dirname "$f")"; cp -p "$f" "$keep/$f"
  done
  git checkout -- .                  # the tree was clean before the step, so this undoes its doing
  git ls-files --others --exclude-standard | sort > "$before.after"
  comm -13 "$before" "$before.after" | while IFS= read -r f; do rm -f "$f"; done
  # Anything the step wrote through the shadow root is a result too, kept beside the rest.
  if [ -n "$shadow" ]; then
    local w
    for w in figure_panels supp_figures figure_source_data; do
      [ -n "$(ls -A "$shadow/$w" 2>/dev/null)" ] || continue
      mkdir -p "$keep/_fcgl_root/$w"
      cp -a "$shadow/$w/." "$keep/_fcgl_root/$w/" 2>/dev/null || true
    done
    # The shadow is a precaution, not a proof. This is the proof: if the step reached the real
    # folder anyway, say so and fail the step, because nothing here can put those bytes back.
    local escaped; escaped=$(find "$real" -type f -newer "$rstamp" -not -path '*/.snapshot/*' 2>/dev/null | wc -l)
    if [ "$escaped" -gt 0 ]; then
      echo "ESCAPED THE SANDBOX: $s wrote $escaped file(s) into $real, which git cannot restore:" >&2
      find "$real" -type f -newer "$rstamp" -not -path '*/.snapshot/*' 2>/dev/null | sed "s|^|  |" >&2
      rc=1
    fi
    unset FCGL_ROOT
  fi
  rm -f "$before" "$before.after" "$stamp" "$rstamp"
  return $rc
}

case "${1:-}" in
  steps) steps; exit 0 ;;
  verify|submit) ;;
  *) echo "usage: $(basename "$0") verify|submit|steps [STEP ...]"; steps; exit 2 ;;
esac
MODE=$1; shift
SEL=${*:-$ALL}
mkdir -p "$L"

if [ "$MODE" = submit ]; then
  for s in $SEL; do
    bsub -q long -n 4 -R "span[hosts=1] rusage[mem=48G]" -M 48G -J vf${T}_$s \
      -o "$L/lsf_$s.txt" "$W/scripts/runners/rebuild_and_verify_20261223.sh verify $s" \
      || { echo "bsub refused $s"; exit 1; }
  done
  echo "submitted: $SEL   (results and the comparison land in $O)"; exit 0
fi

LOCK=$O/.step.lock; : > "$LOCK"; exec 9<>"$LOCK"

for s in $SEL; do
  echo "== $s"
  if in_place "$s"; then
    if [ -n "$(git status --porcelain --untracked-files=no)" ]; then
      echo "  SKIPPED: $s writes into the checkout, and the working tree is not clean."
      echo "           Commit or stash first -- git status shows what is pending."
      echo "$s skipped-dirty-tree $(date -Is)" >> "$L/SUMMARY.txt"; continue
    fi
    flock -x 9; guarded_step "$s" > "$L/$s.log" 2>&1; rc=$?; flock -u 9
    cmp_run=$O/$s/_inplace
    cmp_dest=".=$W"
    # Files the step wrote through the shadow root compare against the real folder they would
    # have overwritten, one mapping per write target, repository-relative paths last.
    for w in figure_panels supp_figures figure_source_data; do
      [ -d "$O/$s/_inplace/_fcgl_root/$w" ] || continue
      [ -d "$W/../misc/data/$w" ] || continue
      cmp_dest="_fcgl_root/$w=$(cd "$W/../misc/data/$w" && pwd) $cmp_dest"
    done
  else
    flock -s 9; run_step "$s" > "$L/$s.log" 2>&1; rc=$?; flock -u 9
    cmp_run=$O/$s; cmp_dest=$(dest_of "$s")
  fi
  # Record the exit status before deciding whether there is anything to compare: a step whose
  # output is not promoted (wf34) still has to report that it crashed.
  echo "$s exit=$rc $(date -Is)" >> "$L/SUMMARY.txt"
  if [ $rc -ne 0 ]; then echo "  FAILED (exit $rc); see $L/$s.log"; fi
  if [ -z "$cmp_dest" ]; then
    echo "  no promoted copy: this step's output is not on the shelf, so there is nothing to compare."
    continue
  fi
  [ -d "$cmp_run" ] || continue
  python3 -I - "$cmp_run" "$cmp_dest" <<'PY'
import os, re, sys, hashlib
run = sys.argv[1]
rules = [r.split('=', 1) for r in sys.argv[2].split()]   # [[prefix, destination], ...]
unmapped = []
# A re-run always rewrites its own record of when and where it ran; that is not a result.
RECORD = re.compile(r'(session_?info|input_sha256|provenance|run_manifest|README)', re.I)
DATEY  = re.compile(rb'/(CreationDate|ModDate) ?\([^)]*\)')
changed, record, absent, same = [], [], 0, 0
for root, _, files in os.walk(run):
    for f in files:
        rel = os.path.relpath(os.path.join(root, f), run)
        if rel.startswith('logs/'):
            continue
        hit = None
        for pre, dst in rules:
            if pre == '.':
                hit = os.path.join(dst, rel); break
            if rel == pre:
                hit = os.path.join(dst, os.path.basename(rel)); break
            if rel.startswith(pre + os.sep):
                hit = os.path.join(dst, os.path.relpath(rel, pre)); break
        if hit is None:
            unmapped.append(rel)
            continue
        d = hit
        if not os.path.isfile(d):
            absent += 1
            continue
        a, b = open(os.path.join(run, rel), 'rb').read(), open(d, 'rb').read()
        if f.lower().endswith('.pdf'):
            a, b = DATEY.sub(b'', a), DATEY.sub(b'', b)
        if a == b:
            same += 1
            continue
        (record if RECORD.search(rel) else changed).append(rel)
for r in sorted(changed):
    print('  CHANGED  ', r)
for r in sorted(record)[:3]:
    print('  RUNRECORD', r)
print(f'  {len(changed)} changed, {len(record)} run-record only, {same} identical, '
      f'{absent} file(s) the run writes that the shelf does not hold')
if unmapped:
    print(f'  {len(unmapped)} file(s) outside every rule, e.g. ' + ', '.join(sorted(unmapped)[:3]))
if not (changed or record or same):
    print('  NOTHING COMPARED: the step produced no file that the shelf also holds.')
    print('  Treat this as a failure of the check, not as agreement.')
PY
done
echo; echo "Re-run output and logs: $O"
echo "Nothing was promoted. To adopt a CHANGED result, promote that run folder:"
echo "  python3 -I scripts/runners/promote_run_20261222.py $O/<step> <its destination>"
echo "then refresh the panel manifest and ledgers and run every validator before committing."
