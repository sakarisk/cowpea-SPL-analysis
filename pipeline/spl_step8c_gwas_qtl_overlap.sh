#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=standard
#SBATCH --job-name=spl_gwas
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/spl_gwas_%j.out
# Edit GWAS and QTL below (globs allowed), then: sbatch spl_step8c_gwas_qtl_overlap.sh
set -uo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
GWAS="${GWAS:-/PATH/TO/gwas_results/*.csv}"      # SNP tables: chr, pos, p, trait
QTL="${QTL:-/PATH/TO/qtl_intervals.csv}"          # chr, start, end, trait
WIN=${WIN:-100000}; PTHR=${PTHR:-1e-5}
cd $P; mkdir -p fig8 logs
PY=""; for e in $E/*; do [ -x $e/bin/python ] && $e/bin/python -c "import pandas" 2>/dev/null && PY=$e/bin/python && break; done
echo "python=$PY"; [ -n "$PY" ] || exit 1
$PY spl_step8c_gwas_qtl_overlap.py --gene_table $P/VuSPL_gene_table.csv --gwas $GWAS --qtl $QTL --win $WIN --p $PTHR --out fig8/VuSPL
