#!/usr/bin/env bash
#SBATCH --job-name=spl_de
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=standard
#SBATCH --output=logs/spl_de_%j.out
#SBATCH --time=02:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=2
# spl_step7_deseq2_contrasts.sh
# Submit from the project folder:  mkdir -p logs && sbatch spl_step7_deseq2_contrasts.sh
set -uo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
cd "$PROJ" || exit 1
eval "$(conda shell.bash hook)"
conda activate ${ENVS}/spl_wgcna
OUT=$PROJ/hisat_results/deseq2_fig6
mkdir -p "$OUT" send
Rscript spl_step7_deseq2_contrasts.R hisat_results/counts_matrix.csv assets/samplesheet.csv assets/ref/VuSPL_gene_table.csv "$OUT" 2>&1 | tee "$OUT.log"
cp -f "$OUT.log" send/deseq2_fig6.log
cp -f "$OUT/VuSPL_deseq2_contrasts.csv" send/VuSPL_deseq2_contrasts.csv
cp -f "$OUT/deseq2_contrast_summary.csv" send/deseq2_contrast_summary.csv
ls -lh send/deseq2_fig6.log send/VuSPL_deseq2_contrasts.csv send/deseq2_contrast_summary.csv
