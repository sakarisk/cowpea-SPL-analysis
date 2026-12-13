#!/bin/bash
#SBATCH --cluster=YOUR_CLUSTER
#SBATCH --partition=standard
#SBATCH --account=YOUR_ACCOUNT
set -eo pipefail
source "$SLURM_SUBMIT_DIR/../conda_run/config.sh"
source "$SLURM_SUBMIT_DIR/grn_config.sh"
source "$CONDA_SH"; conda activate "$ENVS/spl_grn"
STEP=${1:?step}
CORES=${SLURM_CPUS_PER_TASK:-4}
mkdir -p "$GRN_WORK"
if [ "${GRN_ALL_REGULATORS:-0}" = 1 ]; then TFARGS="--allow_all_regulators 1"; else TFARGS="--tf_list $GRN_TF_LIST"; fi
echo "step=$STEP host=$(hostname) start=$(date)"
case "$STEP" in
prep)
  Rscript "$PROJ/bin/grn_genie3.R" prep --work "$GRN_WORK" --counts "$GRN_COUNTS" \
    --samplesheet "$SAMPLESHEET" $TFARGS --gene_table "$GENE_TABLE" \
    --exclude "$GRN_EXCLUDE" --batch "$GRN_BATCH" --min_count "$GRN_MIN_COUNT" \
    --min_samples "$GRN_MIN_SAMPLES" --max_targets "$GRN_MAX_TARGETS" \
    --n_trees "$GRN_N_TREES" --cores "$CORES"
  ;;
run)
  Rscript "$PROJ/bin/grn_genie3.R" run --work "$GRN_WORK" --chunk "$SLURM_ARRAY_TASK_ID" \
    --nchunks "$NCHUNKS" --cores "$CORES"
  ;;
merge)
  Rscript "$PROJ/bin/grn_genie3.R" merge --work "$GRN_WORK" --nchunks "$NCHUNKS" --top_edges "$GRN_TOP_EDGES"
  ;;
*) echo "unknown step"; exit 1 ;;
esac
echo "step=$STEP finished $(date)"
