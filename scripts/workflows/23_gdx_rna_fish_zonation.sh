#!/usr/bin/env bash
# Workflow 23: whole-section RNA FISH zonation in sham and gonadectomised csb177 livers.
#
# Segments every Cyp2e1/Cyp2f2 RNA FISH section into pericentral (PC) and periportal (PP)
# tissue with a rule that is invariant to staining gain and offset, compares % PP between
# female sham, male sham and male GDX (Welch t-test), and renders Figure 5B.
# Plan: docs/workflow_plans/23_gdx_rna_fish_zonation.md
#
# Usage, from the repository root:
#   bash scripts/workflows/23_gdx_rna_fish_zonation.sh --output=results/runs/FRESH_DIR [options]
#   bash scripts/workflows/23_gdx_rna_fish_zonation.sh --validate-only [options]
#
# Input (one of):
#   --vsi=DIR                 raw Olympus VS200 .vsi slides; exported to pyramid level 13 first
#   --level-dir=DIR           an existing level-13 OME-TIFF export (skips the export)
#   --from-segmentation=DIR   a completed run or the published result folder: re-runs the
#                             statistics and figures from its segment_maps/ and tables/
# Options:
#   --cohort=gdx|cyp2c38ko    gdx (default): csb177, Figure 5B. cyp2c38ko: csb327 male WT versus
#                             hetKO (n = 6 per genotype), Figure S14E hetKO arm
#   --scheduler=local|lsf     per-slide segmentation sequentially (default) or one LSF job per slide
#   --lsf-queue=long --lsf-mem=40G
#   --python=PATH             Python of the environment in scripts/core/gdx_rna_fish/environment.yml
#   --bftools=DIR             directory holding bfconvert and showinf (export only)
#
# Each slide needs about 15 GB and 7 minutes. Running many slides at once on a login node
# can exceed a per-user memory limit, and the workers then die without an error: use LSF.
set -euo pipefail

usage() { sed -n '9,26p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-1}"; }
die() { echo "Workflow 23: $*" >&2; exit 1; }

WF=scripts/workflows/23_gdx_rna_fish_zonation.sh
CORE=scripts/core/gdx_rna_fish
COHORT=gdx
for arg in "$@"; do case $arg in --cohort=*) COHORT=${arg#*=} ;; esac; done
ART=
case $COHORT in
  # ART: the slide and scanner pictures of the Figure 5B heading row, which figure_4b_gdx.py draws.
  gdx) DATA=data/RNA_FISH/gdx_csb177; SAMPLES=$DATA/csb177_fish_samples.csv; NEXP=17
       ART="$DATA/artwork/rna_fish_slide.png $DATA/artwork/slide_scanner.png" ;;
  cyp2c38ko) DATA=data/RNA_FISH/cyp2c38ko_csb327; SAMPLES=$DATA/csb327_fish_samples.csv; NEXP=12 ;;
  *) die "--cohort must be gdx or cyp2c38ko" ;;
esac
ACQ=$DATA/acquisition.tsv
EXCLUDED=$DATA/excluded_scans.csv
[ -f "$WF" ] && [ -d "$CORE" ] || die "run from the repository root"
ROOT=$PWD

OUTPUT= VSI= LEVEL_DIR= FROM_SEG= SCHED=local QUEUE=long MEM=40G VALIDATE=0
PY=${FISH_PY:-python3}
BF=${BF:-$(dirname "$(command -v bfconvert 2>/dev/null || echo /missing/bfconvert)")}
for arg in "$@"; do
  case $arg in
    --output=*) OUTPUT=${arg#*=} ;;
    --cohort=*) ;;
    --vsi=*) VSI=${arg#*=} ;;
    --level-dir=*) LEVEL_DIR=${arg#*=} ;;
    --from-segmentation=*) FROM_SEG=${arg#*=} ;;
    --scheduler=*) SCHED=${arg#*=} ;;
    --lsf-queue=*) QUEUE=${arg#*=} ;;
    --lsf-mem=*) MEM=${arg#*=} ;;
    --python=*) PY=${arg#*=} ;;
    --bftools=*) BF=${arg#*=} ;;
    --validate-only) VALIDATE=1 ;;
    --help|-h) usage 0 ;;
    *) echo "Unknown argument: $arg" >&2; usage ;;
  esac
done

# ---------------------------------------------------------------- checks (no writes)
n_inputs=0
for v in "$VSI" "$LEVEL_DIR" "$FROM_SEG"; do [ -n "$v" ] && n_inputs=$((n_inputs + 1)); done
[ "$n_inputs" -eq 1 ] || die "give exactly one of --vsi, --level-dir or --from-segmentation"
case $SCHED in local|lsf) ;; *) die "--scheduler must be local or lsf" ;; esac
for f in "$ACQ" "$SAMPLES" "$EXCLUDED" $ART; do [ -s "$f" ] || die "missing $f"; done
"$PY" -I -c "import numpy, scipy, skimage, tifffile, pandas, matplotlib" 2>/dev/null \
  || die "the Python at '$PY' lacks numpy/scipy/scikit-image/tifffile/pandas/matplotlib; see $CORE/environment.yml"

SLIDES=$(tail -n +2 "$ACQ" | cut -f1 | grep -vxF -f <(tail -n +2 "$EXCLUDED" | cut -d, -f1))
N=$(echo "$SLIDES" | wc -l)
[ "$N" -eq "$NEXP" ] || die "expected $NEXP sections after exclusions, found $N"

if [ -n "$FROM_SEG" ]; then
  FROM_SEG=$(cd "$FROM_SEG" && pwd)
  [ "$(ls "$FROM_SEG"/segment_maps/*.map.npz 2>/dev/null | wc -l)" -eq "$NEXP" ] || die "$FROM_SEG/segment_maps needs $NEXP maps"
  for t in segment_per_slide.csv segment_tiles.csv; do [ -s "$FROM_SEG/tables/$t" ] || die "missing $FROM_SEG/tables/$t"; done
elif [ -n "$LEVEL_DIR" ]; then
  LEVEL_DIR=$(cd "$LEVEL_DIR" && pwd)
  for f in $SLIDES; do [ -s "$LEVEL_DIR/$f.ome.tif" ] || die "missing $LEVEL_DIR/$f.ome.tif"; done
else
  VSI=$(cd "$VSI" && pwd)
  for f in $SLIDES; do [ -s "$VSI/$f.vsi" ] || die "missing $VSI/$f.vsi"; done
  [ -x "$BF/bfconvert" ] && [ -x "$BF/showinf" ] || die "bfconvert/showinf not found; give --bftools=DIR"
fi
if [ "$SCHED" = lsf ] && [ -z "$FROM_SEG" ]; then
  command -v bsub >/dev/null && command -v bwait >/dev/null || die "--scheduler=lsf needs bsub and bwait"
fi
if [ "$VALIDATE" = 1 ]; then
  echo "Workflow 23: inputs verified for $N sections (scheduler $SCHED). Nothing written."
  exit 0
fi

[ -n "$OUTPUT" ] || die "--output is required"
case $(realpath -m "$OUTPUT")/ in
  "$PWD"/results/current/*|"$PWD"/results/figure_panels/*|"$PWD"/data/*|"$PWD"/scripts/*)
    die "--output must not point into published results, canonical panels, data or scripts" ;;
esac
[ -e "$OUTPUT" ] && die "choose a fresh output directory: $OUTPUT"

# ---------------------------------------------------------------- run
# record the code state before anything runs: commit, and whether the code or inputs differ from it
COMMIT=$(git rev-parse HEAD)
DIRTY=$(git status --porcelain -- "$CORE" "$WF" "$ACQ" "$SAMPLES" "$EXCLUDED" $ART | wc -l)
mkdir -p "$OUTPUT"
OUT=$(cd "$OUTPUT" && pwd)
mkdir -p "$OUT"/{code,work/parts,logs,segment_maps,tables,figures,qc_segment,panels,source_data}
# LSF jobs and later steps run this frozen copy, so editing the repository mid-run is harmless
cp -p "$CORE"/*.py "$CORE"/*.sh "$CORE"/environment.yml "$ROOT/scripts/core/sex_symbol.py" "$OUT/code/"
RUNPY="$PY -I -W ignore"
cd "$OUT"

per_slide_segment () {
  local level=$1 cmd ids=()
  for f in $SLIDES; do
    cmd="$RUNPY code/fish_zone_segment.py $level $ROOT/$ACQ $ROOT/$SAMPLES $OUT work/parts $f"
    if [ "$SCHED" = lsf ]; then
      ids+=($(bsub -q "$QUEUE" -R "rusage[mem=$MEM]" -J "wf23_$f" -o "logs/segment_$f.log" \
        "cd $OUT && $cmd" | sed -n 's/.*<\([0-9]*\)>.*/\1/p'))
    else
      echo "segmenting $f"; $cmd > "logs/segment_$f.log" 2>&1 || die "segmentation failed: logs/segment_$f.log"
    fi
  done
  if [ "$SCHED" = lsf ]; then
    bwait -w "$(printf 'ended(%s) && ' "${ids[@]}" | sed 's/ && $//')"
    for f in $SLIDES; do grep -q "Successfully completed" "logs/segment_$f.log" \
      || die "LSF job failed: $OUT/logs/segment_$f.log"; done
  fi
}

if [ -n "$FROM_SEG" ]; then
  cp -p "$FROM_SEG"/segment_maps/*.map.npz segment_maps/
  cp -p "$FROM_SEG"/tables/segment_per_slide.csv "$FROM_SEG"/tables/segment_tiles.csv tables/
  INPUT_FILES=$(ls "$FROM_SEG"/segment_maps/*.map.npz "$FROM_SEG"/tables/segment_per_slide.csv "$FROM_SEG"/tables/segment_tiles.csv)
else
  if [ -n "$VSI" ]; then
    LEVEL_DIR=$OUT/work/level13
    echo "exporting level 13 from $VSI"
    if [ "$SCHED" = lsf ]; then
      bsub -K -q "$QUEUE" -R "rusage[mem=64G]" -J wf23_export -o logs/export.log \
        "cd $OUT && BF=$BF bash code/export_level.sh $VSI work 13" >/dev/null || die "export failed: logs/export.log"
    else
      BF=$BF bash code/export_level.sh "$VSI" work 13 > logs/export.log 2>&1 || die "export failed: logs/export.log"
    fi
    cmp -s work/acquisition.tsv "$ROOT/$ACQ" || echo "NOTE: exported acquisition table differs from $ACQ" >&2
  fi
  per_slide_segment "$LEVEL_DIR"
  $RUNPY code/fish_zone_segment.py --gather work/parts tables "$NEXP"
  mv work/parts/*.map.npz segment_maps/
  INPUT_FILES=$(for f in $SLIDES; do echo "$LEVEL_DIR/$f.ome.tif"; done)
fi

# statistics, overview and Figure 5B (all read the segmentation only)
if [ "$COHORT" = cyp2c38ko ]; then
  $RUNPY code/hetko_zone_summary.py "$OUT" "$ROOT/$SAMPLES" > tables/segment_summary_stdout.txt
else
  $RUNPY code/fish_zone_segment_summary.py tables > tables/segment_summary_stdout.txt
  mv tables/fish_zone_segment.pdf figures/
  $RUNPY code/fish_overview_figure.py segment_maps "$ROOT/$SAMPLES" tables/segment_per_slide.csv \
    figures/gdx_fish_segmentation_overview.jpg > logs/overview_stdout.txt
  mkdir -p work/figure5b
  $RUNPY code/figure_4b_gdx.py segment_maps "$ROOT/$SAMPLES" tables/segment_per_slide.csv \
    tables/segment_tests.csv work/figure5b/Figure5B "$ROOT/$DATA/artwork" > logs/figure4b_stdout.txt
  mv work/figure5b/Figure5B.pdf panels/
  # Figure5B_* since the panel was relettered; these three lines still said Figure4B_* and the run
  # stopped on them (28 December 2026). Figure5B_effects.csv is new with the effect-and-interval
  # brackets of the same day.
  mv work/figure5b/Figure5B_plot.pdf figures/Figure5B_dotplot_only.pdf
  mv work/figure5b/Figure5B_points.csv work/figure5b/Figure5B_summary.csv \
     work/figure5b/Figure5B_fields.csv work/figure5b/Figure5B_effects.csv source_data/
fi
[ -z "$(ls -A qc_segment)" ] && rmdir qc_segment

# provenance
{
  echo "role,path,bytes,sha256"
  for f in "$ROOT/$ACQ" "$ROOT/$SAMPLES" "$ROOT/$EXCLUDED"; do
    echo "Section metadata,${f#$ROOT/},$(stat -c %s "$f"),$(sha256sum "$f" | cut -c1-64)"
  done
  for f in $ART; do
    echo "Figure 5B heading-row picture,$f,$(stat -c %s "$ROOT/$f"),$(sha256sum "$ROOT/$f" | cut -c1-64)"
  done
  for f in $INPUT_FILES; do
    role="Level-13 OME-TIFF export"; [ -n "$FROM_SEG" ] && role="Saved segmentation"
    echo "$role,$f,$(stat -c %s "$f"),$(sha256sum "$f" | cut -c1-64)"
  done
} > input_sha256.csv
"$PY" -I - "$COMMIT" "$DIRTY" "$SCHED" "${VSI:-}" "${LEVEL_DIR:-}" "${FROM_SEG:-}" "$COHORT" > run_manifest.json <<'PYEOF'
import json, platform, sys, datetime
import numpy, scipy, skimage, tifffile, pandas, matplotlib
commit, dirty, sched, vsi, level, from_seg, cohort = sys.argv[1:8]
print(json.dumps({
    "workflow": "23", "cohort": cohort, "created": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    "repository_commit": commit, "uncommitted_workflow_code_or_inputs": int(dirty) > 0,
    "scheduler": sched, "vsi_dir": vsi or None, "level13_dir": level or None, "from_segmentation": from_seg or None,
    "python": platform.python_version(),
    "packages": {m.__name__: m.__version__ for m in (numpy, scipy, skimage, tifffile, pandas, matplotlib)},
}, indent=2))
PYEOF
rm -rf work/figure5b
echo "Workflow 23 finished: $OUT"
