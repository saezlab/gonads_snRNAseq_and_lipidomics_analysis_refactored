#!/bin/bash
# MOON TF -> lipid (V2 currency policy, 4 and 6 layers) on the current one-row-per-lipid panel
W=$(cd "$(dirname "$0")/../.." && pwd); cd "$W" || exit 1
# MOON_ENV is the prefix of an environment holding the pinned packages; without it R_LIBS is used as set.
[ -n "$MOON_ENV" ] && { export PATH=$MOON_ENV/bin:$PATH R_ENVIRON_USER=/nonexistent R_PROFILE_USER=/nonexistent R_LIBS_USER=/nonexistent; unset R_LIBS; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
A=scripts/moon/ancillary; O=${1:-results/causal_modelling/factor1_current}; L=results/runs/rerun_logs; mkdir -p $L
[ -e $O ] && { echo "refusing: $O exists"; exit 2; }
Rscript $A/build_current_factor1_inputs.R --output=$O/inputs > $L/moon_inputs.log 2>&1 || { echo FAILED inputs; exit 1; }
one(){ d=$1; Rscript $A/run_expanded_factor1_tf_to_lipid.R --config=scripts/moon/config/factor1_current_expanded_species.json --mode=expanded --currency-policy=no_generic_substrate --currency-edges=support/cosmos_mouse/moon_currency_substrate_edges_v2.csv --layer-consistent --pruning-steps=6 --layers=$d --output=$O/layers$d > $L/moon_fit$d.log 2>&1 \
 && Rscript $A/reextract_expanded_factor1_thresholds.R --fit=$O/layers$d --layer-consistent --output=$O/layers${d}_thresholds > $L/moon_thr$d.log 2>&1 \
 && python3 $A/export_expanded_factor1_network.py --results=$O/layers${d}_thresholds --pruned-pkn=$O/layers$d/pkn_final_uncompressed.csv > $L/moon_exp$d.log 2>&1; local rc=$?; echo "moon_layers$d exit=$rc $(date -Is)" >> $L/SUMMARY.txt; return $rc; }
one 4 & p4=$!; one 6 & p6=$!; rc=0; wait $p4 || rc=1; wait $p6 || rc=1; exit $rc
