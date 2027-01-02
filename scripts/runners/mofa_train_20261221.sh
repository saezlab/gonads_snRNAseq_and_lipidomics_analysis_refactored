#!/bin/bash
# 21 Dec 2026, task 28: train the Workflow 04 MOFA models (5-15 factors) as separate LSF jobs,
# with Workflow 04's options (write_MOFA_options_file defaults; convergence_mode slow, seed 1),
# on CPU (the cached models record gpu_mode 0). Two uses:
#   parity: the tracked MOFA_data.RData (1,254 lipids) -> must reproduce the cached models
#   dedup:  MOFA_data.RData written by the re-run of Workflow 04 (1,070 lipids)
# Usage: mofa_train_20261221.sh MOFA_DATA_RDATA OUT_DIR    (submits one job per factor count)
set -u
W=$(cd "$(dirname "$0")/../.." && pwd)
cd "$W" || exit 1
IN=$1; OUT=$2
PY=/omics/odcf/analysis/OE0538_projects/DO-0012/miniforge3/envs/mofa/bin/python
R=/software/R/4.4.3-GCCcore-14.1.0/bin/Rscript
if [ -e "$OUT/MOFA_input.csv" ]; then echo "refusing: $OUT already has an input"; exit 2; fi
mkdir -p "$OUT/logs"
$R -e "load('$IN'); stopifnot(exists('MOFA_data')); readr::write_csv(MOFA_data, '$OUT/MOFA_input.csv'); print(table(MOFA_data\$view)/length(unique(MOFA_data\$sample)))" > "$OUT/logs/prepare.log" 2>&1 || { echo "prepare failed"; exit 3; }
OUTA=$(cd "$OUT" && pwd)
for k in $(seq 5 15); do
  o="$OUTA/options_${k}.csv"
  printf 'input_file,output_file,scale_groups,scale_views,factors,spikeslab_weights,spikeslab_factors,ard_factors,ard_weights,iter,convergence_mode,startELBO,freqELBO,dropR2,gpu_mode,verbose,seed,length,likelihood_1,likelihood_2,likelihood_3,likelihood_4,likelihood_5,likelihood_6\n' > "$o"
  printf '%s,%s,False,False,%s,True,False,True,True,1000,slow,1,1,0.001,False,False,1,6,gaussian,gaussian,gaussian,gaussian,gaussian,gaussian\n' "$OUTA/MOFA_input.csv" "$OUTA/mofa_res_${k}factor.hdf5" "$k" >> "$o"
  bsub -q medium -n 4 -R "rusage[mem=24G]" -M 24G -J "mofa_$(basename $OUT)_$k" -o "$OUTA/logs/lsf_$k.txt" \
    "cd $W && OMP_NUM_THREADS=4 $PY scripts/mofa/mofa2.py $o > $OUTA/logs/train_$k.log 2>&1; echo \"$k exit=\$? \$(date -Is)\" >> $OUTA/logs/SUMMARY.txt"
done
