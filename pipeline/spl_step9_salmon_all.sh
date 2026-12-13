#!/usr/bin/env bash
#SBATCH --job-name=spl_salmon
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=standard
#SBATCH --output=logs/spl_salmon_%j.out
#SBATCH --time=04:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=2
# spl_step9_salmon_all.sh: salmon gene-level matrix, TPM + Tau, per-study VST, DESeq2 contrasts.
# Submit from the project folder:  mkdir -p logs && sbatch spl_step9_salmon_all.sh
set -uo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
cd "$PROJ" || exit 1
eval "$(conda shell.bash hook)"
OUT=$PROJ/salmon_gene; mkdir -p "$OUT" send
CAT=assets/ref/VuSPL_gene_table.csv; [ -s "$CAT" ] || CAT=VuSPL_gene_table.csv
echo "gene table: $CAT"
# 1. gene-level matrices (R: tximport, DESeq2)
conda activate $ENVS/spl_wgcna
Rscript spl_step9_salmon_gene.R conda_results/quant "$OUT" hisat_results/counts_matrix.csv 2>&1 | tee "$OUT/step9_gene.log" || exit 3
[ -s "$OUT/salmon_gene_counts.csv" ] || { echo "no salmon gene matrix"; exit 4; }
# 2. per-study VST and DESeq2 contrasts on the salmon counts (same scripts and designs as before)
Rscript spl_step5_vst_per_study.R "$OUT/salmon_gene_counts.csv" assets/samplesheet.csv "$OUT/vst_per_study" 2>&1 | tee "$OUT/vst_per_study.log"
mkdir -p "$OUT/deseq2_fig6"
Rscript spl_step7_deseq2_contrasts.R "$OUT/salmon_gene_counts.csv" assets/samplesheet.csv "$CAT" "$OUT/deseq2_fig6" 2>&1 | tee "$OUT/deseq2_fig6.log"
conda deactivate
# 3. TPM and Tau (python with pandas)
PY=""; for e in spl_grn spl_itak spl_phylo spl_ortho spl_blast; do [ -x $ENVS/$e/bin/python ] && $ENVS/$e/bin/python -c 'import pandas,numpy' 2>/dev/null && PY=$ENVS/$e/bin/python && break; done
[ -n "$PY" ] || { echo "no python env with pandas"; exit 5; }
$PY spl_step9b_tpm_tau.py "$OUT/salmon_gene_TPM.csv" assets/samplesheet.csv "$CAT" "$OUT/tpm" 2>&1 | tee "$OUT/tpm_tau.log"
# 4. bundle the small files to send back
tar -czf send/salmon_vst_per_study_matrices.tar.gz -C "$OUT/vst_per_study" .
cp -f "$OUT"/step9_gene.log "$OUT"/vst_per_study.log "$OUT"/deseq2_fig6.log "$OUT"/tpm_tau.log send/ 2>/dev/null
cp -f "$OUT/tpm/VuSPL_TPM_all_runs.csv" send/salmon_VuSPL_TPM_all_runs.csv
cp -f "$OUT/tpm/VuSPL_atlas_TPM_by_tissue_Tau.csv" send/salmon_VuSPL_atlas_TPM_by_tissue_Tau.csv
cp -f "$OUT/deseq2_fig6/VuSPL_deseq2_contrasts.csv" send/salmon_VuSPL_deseq2_contrasts.csv
cp -f "$OUT/deseq2_fig6/deseq2_contrast_summary.csv" send/salmon_deseq2_contrast_summary.csv
ls -lh send/salmon_* send/step9_gene.log send/vst_per_study.log send/deseq2_fig6.log send/tpm_tau.log
