#!/bin/bash
# Submit figure scripts to LSF instead of running them on the login VM.
#
#   ./run_on_cluster.sh figure_s4.R figure_s18.R     # 64G each, queue long
#   MEM=400G ./run_on_cluster.sh figure_4.R          # override the reservation
#
# Running these locally gets the process OOM-killed: the scripts that load the
# 2.7 GB pcppheps_score.rds and run Seurat over 466,412 nuclei (figure_4.R,
# figure_s4.R, figure_s5.R, figure_s6.R, figure_s18.R, figure_s19.R) and the
# P14 zonation section of scripts/workflows/00f_p14_preprocessing.R (submit that one by hand: only
# scripts of this folder are found here). A local kill is silent apart from "Killed" in the log, and the
# half-written panels then feed the assembler, so always submit the heavy ones.
#
# Queue 'long' allows up to 250 G and 600 min; the default MEMLIMIT is only
# 10 G, so the rusage reservation is not optional.
#
# Each job writes bsub_<script>.log next to this script's log directory and
# calls assemble_supp_figures.py itself at the end, as a local run would.
set -u

DIR=$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)   # this script's own directory
LOGDIR=${LOGDIR:-$DIR/.cluster_logs}
# Measured peaks on 26 Nov 2026, before the 28-29 Nov split and renumbering
# (so the script names then do not map onto today's): 36.5 G and 38.8-43.9 G
# for the two pcppheps scripts, 0.5 G for figure_2.R. 64 G leaves headroom and schedules sooner than a 200 G
# reservation; raise it with MEM= for anything heavier.
MEM=${MEM:-64G}
QUEUE=${QUEUE:-long}

mkdir -p "$LOGDIR"
RTMP="$LOGDIR/.rtmp"

if [ $# -eq 0 ]; then
    echo "usage: $0 figure_s4.R [figure_s18.R ...]" >&2
    exit 1
fi

for f in "$@"; do
    base=$(basename "$f")
    if [ ! -f "$DIR/$base" ]; then
        echo "no such script: $DIR/$base" >&2
        exit 1
    fi
    # Run from a scratch directory, not from the scripts folder. Several scripts
    # follow the house pattern of letting a plot auto-print and then picking it
    # up with ggsave(last_plot()); each such call also writes a page to
    # Rplots.pdf in the working directory, which had grown to 67 MB. The scripts
    # use absolute paths throughout, so the working directory is free, and the
    # stray file is discarded with the scratch directory. Not --vanilla: that skips
    # ~/.Renviron, which names the R library, and the job then stops at library(ggplot2).
    bsub -R "rusage[mem=$MEM]" -q "$QUEUE" \
         -J "${base%.R}" \
         -o "$LOGDIR/bsub_${base%.R}.log" \
         /bin/sh -c "mkdir -p '$RTMP' && cd '$RTMP' && Rscript '$DIR/$base'; st=\$?; rm -f '$RTMP/Rplots.pdf'; exit \$st"
done

echo
echo "watch with:  bjobs"
echo "logs in:     $LOGDIR"
