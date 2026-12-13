#!/bin/bash
# bash submit_grn.sh prep
# bash submit_grn.sh run [NCHUNKS=40] [TIME=08:00:00]
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"
source ../conda_run/config.sh; source ./grn_config.sh
export SLURM_CLUSTERS=${CLUSTER:-YOUR_CLUSTER}
LOG=$PWD/logs; mkdir -p "$LOG"
sub() { sbatch --parsable --kill-on-invalid-dep=yes "$@" | cut -d';' -f1; }
case "${1:?prep or run}" in
prep)
  for f in "$GRN_COUNTS" $([ "${GRN_ALL_REGULATORS:-0}" = 1 ] || echo "$GRN_TF_LIST") "$SAMPLESHEET" "$ENVS/spl_grn/bin/Rscript"; do
    [ -s "$f" ] || { echo "MISSING: $f"; exit 1; }
  done
  J=$(sub -J grn_prep --cpus-per-task=16 --mem=48G --time=03:00:00 -o "$LOG/%x_%j.out" -e "$LOG/%x_%j.err" ./grn_step.sbatch prep)
  echo "prep job $J   (read the ESTIMATE line in logs/grn_prep_$J.err)"
  ;;
run)
  NCH=${2:-40}; T=${3:-08:00:00}
  [ -s "$GRN_WORK/grn_input.rds" ] || { echo "Run the prep phase first"; exit 1; }
  export NCHUNKS=$NCH
  J1=$(sub -J grn_run --array=1-$NCH%10 --cpus-per-task=16 --mem=16G --time=$T \
        -o "$LOG/%x_%A_%a.out" -e "$LOG/%x_%A_%a.err" ./grn_step.sbatch run)
  J2=$(sub -J grn_merge --cpus-per-task=2 --mem=32G --time=02:00:00 --dependency=afterok:$J1 \
        -o "$LOG/%x_%j.out" -e "$LOG/%x_%j.err" ./grn_step.sbatch merge)
  echo "run array $J1 ($NCH chunks, $T each, 10 at a time); merge job $J2"
  echo "Results: $GRN_WORK/final"
  ;;
esac
