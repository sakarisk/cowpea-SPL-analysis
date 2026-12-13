#!/bin/bash
#SBATCH --job-name=grnboost2
#SBATCH --cluster=YOUR_CLUSTER
#SBATCH --partition=standard
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=24
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=grn_run/logs/%x_%j.out
#SBATCH --error=grn_run/logs/%x_%j.err
# sbatch grnboost2.sbatch test   -> 200 random targets, prints a projected full runtime
# sbatch grnboost2.sbatch full   -> all targets
set -eo pipefail
MODE=${1:-test}
source "${SLURM_SUBMIT_DIR:-$PWD}/conda_run/config.sh"
source "${SLURM_SUBMIT_DIR:-$PWD}/grn_run/grn_config.sh"
source "$CONDA_SH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
G=$GRN_WORK; O=$G/grnboost2; mkdir -p "$O"
[ -s "$G/grn_input.rds" ] && [ -s "$G/expression_input.csv.gz" ] || { echo "Run the GENIE3 prep phase first"; exit 1; }

# same regulators and gene universe as GENIE3
conda activate "$ENVS/spl_grn"
Rscript -e 'x <- readRDS(commandArgs(TRUE)[1]); writeLines(x$regs, commandArgs(TRUE)[2]); writeLines(x$vu, commandArgs(TRUE)[3])' \
    "$G/grn_input.rds" "$O/regulators.txt" "$O/gene_table_loci.txt"
conda deactivate

LIMIT=0; OUT=$O/grnboost2_edges.tsv.gz
[ "$MODE" = test ] && { LIMIT=200; OUT=$O/test_edges.tsv.gz; }
echo "mode=$MODE host=$(hostname) start=$(date)"
"$ENVS/spl_grnboost/bin/python" "$PROJ/bin/grnboost2_mp.py" --expr "$G/expression_input.csv.gz" \
    --tfs "$O/regulators.txt" --loci "$O/gene_table_loci.txt" --out "$OUT" \
    --workers "$SLURM_CPUS_PER_TASK" --limit "$LIMIT" --top_edges "$GRN_TOP_EDGES"
echo "finished $(date)"
