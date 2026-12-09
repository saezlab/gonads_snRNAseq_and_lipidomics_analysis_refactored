#!/usr/bin/env bash
# GDX csb177 Cyp2e1/Cyp2f2 RNA-FISH: whole pipeline. Run from anywhere:
#   bash run_all.sh            primary analysis: segmentation + overview figure
#   bash run_all.sh --all      also the two superseded analyses (threshold area,
#                              lobular profiles), kept for the record
# Needs: conda env with bftools, numpy, scipy, scikit-image, tifffile, pandas,
# matplotlib (FISH_PY / BF below), LSF (bsub), and the raw .vsi slides (VSI).
# Per-slide steps are one LSF job each (~15 GB, ~7 min); 17 at once exceed the
# 50 GB per-user memory limit of the login nodes.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
VSI=${VSI:-/omics/odcf/analysis/OE0538_projects/DO-0012/imaging/dkfz/20261204_gdx_fish}
FISH_PY=${FISH_PY:-/home/j083d/miniforge3/envs/fish/bin/python}
PY="$FISH_PY -I -W ignore"
ACQ=metadata/acquisition.tsv; SAMPLES=metadata/csb177_fish_samples.csv
SLIDES=$(tail -n +2 "$ACQ" | cut -f1 | grep -vx Image_20261124_CSB177_41_Cyp2e1_Cyp2f2)  # superseded scan (user, 2026-12-08)
mkdir -p work/logs results

# 1. export pyramid level 13 (1.30 um/px) to OME-TIFF; skips slides already exported
bash scripts/export_level.sh "$VSI" work 13
cmp -s work/acquisition.tsv "$ACQ" || echo "NOTE: work/acquisition.tsv differs from $ACQ" >&2

per_slide () {   # $1 = job tag, rest = command with {} for the slide
  local tag=$1; shift; local ids=()
  for f in $SLIDES; do
    ids+=($(bsub -q long -R "rusage[mem=40G]" -J "${tag}_$f" -o "work/logs/${tag}_$f.log" \
      "cd $HERE && ${*//\{\}/$f}" | sed -n 's/.*<\([0-9]*\)>.*/\1/p'))
  done
  bwait -w "$(printf 'ended(%s) && ' "${ids[@]}" | sed 's/ && $//')"
  for f in $SLIDES; do tail -30 "work/logs/${tag}_$f.log" | grep -q "Successfully completed" \
    || { echo "FAILED: $tag $f (work/logs/${tag}_$f.log)" >&2; exit 1; }; done
}

# 2. primary: pericentral / periportal segmentation, intensity-scale free
rm -rf work/segment_parts
per_slide seg "$PY scripts/fish_zone_segment.py work/level13 $ACQ $SAMPLES results work/segment_parts {}"
$PY scripts/fish_zone_segment.py --gather work/segment_parts results
$PY scripts/fish_zone_segment_summary.py results > results/segment_summary_stdout.txt
$PY scripts/fish_overview_figure.py work/segment_parts $SAMPLES results/segment_per_slide.csv \
    results/gdx_fish_segmentation_overview.jpg
$PY scripts/figure_4b_gdx.py work/segment_parts $SAMPLES results/segment_per_slide.csv results/segment_tests.csv results/Figure4B_gdx

if [ "${1:-}" = --all ]; then
  # 3. superseded: Otsu threshold area (depends on staining intensity)
  $PY scripts/fish_zone_area.py work/level13 $ACQ $SAMPLES results
  $PY scripts/fish_zone_area_summary.py results > results/summary_stdout.txt
  # 4. superseded: lobular profiles (profile shape still tracks Cyp2f2 expression)
  rm -rf work/lobular_parts
  per_slide lob "$PY scripts/fish_lobular_profile.py work/level13 $ACQ $SAMPLES results work/lobular_parts {}"
  $PY scripts/fish_lobular_profile.py --gather work/lobular_parts results
  $PY scripts/fish_lobular_profile_summary.py results > results/lobular_summary_stdout.txt
fi
echo "done: results/"
