#!/usr/bin/env bash
#SBATCH --job-name=spl_vst
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=standard
#SBATCH --output=logs/spl_vst_%j.out
#SBATCH --time=01:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
# spl_step5_vst_per_study.sh
# Submit from the project folder:  mkdir -p logs && sbatch spl_step5_vst_per_study.sh
set -uo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
cd "$PROJ" || exit 1
eval "$(conda shell.bash hook)"
conda activate ${ENVS}/spl_wgcna
Rscript -e 'library(DESeq2)' >/dev/null 2>&1 || { echo "DESeq2 not in spl_wgcna; find the env with: for e in ${ENVS}/*; do echo \$e; \$e/bin/Rscript -e 'cat(requireNamespace(\"DESeq2\",quietly=TRUE),\"\n\")'; done"; exit 2; }
OUT=$PROJ/hisat_results/vst_per_study
Rscript spl_step5_vst_per_study.R hisat_results/counts_matrix.csv assets/samplesheet.csv "$OUT" 2>&1 | tee "$OUT.log"
mkdir -p send
tar -czf send/vst_per_study_matrices.tar.gz -C "$OUT" . && cp -f "$OUT.log" send/vst_per_study.log
ls -lh send/vst_per_study_matrices.tar.gz send/vst_per_study.log
