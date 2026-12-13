#!/usr/bin/env bash
#SBATCH --job-name=spl_tpm
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=standard
#SBATCH --output=logs/spl_tpm_%j.out
#SBATCH --time=00:30:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
# spl_step6_tpm.sh
# Submit from the project folder:  mkdir -p logs && sbatch spl_step6_tpm.sh
set -uo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
cd "$PROJ" || exit 1
eval "$(conda shell.bash hook)"
FOUND=""
for e in spl_grn spl_itak spl_phylo spl_ortho; do
  if [ -x "$ENVS/$e/bin/python" ] && "$ENVS/$e/bin/python" -c 'import pandas, numpy' 2>/dev/null; then FOUND=$ENVS/$e; break; fi
done
[ -z "$FOUND" ] && { echo "no env under $ENVS has pandas and numpy"; exit 2; }
echo "python env: $FOUND"
conda activate "$FOUND"
GFF=$(ls assets/ref/*ann2*.gff3* 2>/dev/null | grep -v -i -E 'protein|cds' | head -1)
[ -z "$GFF" ] && { echo "no ann2 GFF3 in assets/ref; ls assets/ref:"; ls assets/ref; exit 3; }
echo "GFF: $GFF"
OUT=$PROJ/hisat_results/tpm
python spl_step6_tpm.py hisat_results/counts_matrix.csv assets/samplesheet.csv "$GFF" assets/ref/VuSPL_gene_table.csv "$OUT" 2>&1 | tee "$OUT.log"
mkdir -p send
cp -f "$OUT.log" send/tpm_step6.log
cp -f "$OUT/VuSPL_TPM_all_runs.csv" send/VuSPL_TPM_all_runs.csv
cp -f "$OUT/VuSPL_atlas_TPM_by_tissue_Tau.csv" send/VuSPL_atlas_TPM_by_tissue_Tau.csv
cp -f "$OUT/gene_lengths_union_exons.csv" send/gene_lengths_union_exons.csv
ls -lh send/tpm_step6.log send/VuSPL_TPM_all_runs.csv send/VuSPL_atlas_TPM_by_tissue_Tau.csv send/gene_lengths_union_exons.csv "$OUT"/tpm_all_genes_all_runs.csv.gz
