#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=standard
#SBATCH --job-name=spl_ppi
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/spl_ppi_%j.out
# Submit: cd $P && mkdir -p logs && sbatch spl_step8b_ppi_transfer.sh
set -uo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
cd $P; mkdir -p fig8 logs
# cowpea protein FASTA: set explicitly if the auto-find is wrong
PEP=${PEP:-$(ls $P/assets/ref/*.faa $P/assets/ref/*pep* $P/assets/ref/*protein* 2>/dev/null | grep -Ev '\.(fai|gz\.fai)$' | head -1)}
echo "cowpea proteins: $PEP"; [ -s "$PEP" ] || { echo "SET PEP=/path/to/cowpea_proteins.fa"; exit 1; }
case "$PEP" in *.gz) zcat "$PEP" > fig8/cowpea_proteins.faa; PEP=$P/fig8/cowpea_proteins.faa;; esac
SEQ=$P/assets/string_at/3702.protein.sequences.v12.0.fa.gz
LNK=$P/assets/string_at/3702.protein.links.detailed.v12.0.txt.gz
PY=""; AL=""
for e in $E/*; do
  [ -x $e/bin/python ] && $e/bin/python -c "import pandas" 2>/dev/null && [ -z "$PY" ] && PY=$e/bin/python
  [ -x $e/bin/diamond ] && [ -z "$AL" ] && AL="$e/bin/diamond"
  [ -x $e/bin/blastp ] && [ -z "$AL" ] && AL="$e/bin/blastp"
done
echo "proteins used: $PEP ($(grep -c ">" $PEP) sequences)"
echo "python=$PY aligner=$AL"; [ -n "$PY" ] && [ -n "$AL" ] || { echo "no env with pandas or diamond/blastp"; exit 1; }
case "$AL" in
 *diamond) zcat $SEQ > fig8/at_string.faa
   $AL makedb --in fig8/at_string.faa -d fig8/at_string -p 8
   $AL blastp -d fig8/at_string -q $PEP -o fig8/cowpea_vs_at.tsv -p 8 -k 5 -e 1e-5 --outfmt 6 qseqid sseqid pident length evalue bitscore qcovhsp ;;
 *blastp) zcat $SEQ > fig8/at_string.faa; $(dirname $AL)/makeblastdb -in fig8/at_string.faa -dbtype prot -out fig8/at_string
   $AL -db fig8/at_string -query $PEP -out fig8/cowpea_vs_at.tsv -num_threads 8 -max_target_seqs 5 -evalue 1e-5 -outfmt "6 qseqid sseqid pident length evalue bitscore qcovhsp" ;;
esac
[ -s fig8/cowpea_vs_at.tsv ] || { echo "ALIGNMENT EMPTY, stopping"; exit 1; }
$PY spl_step8b_ppi_transfer.py --hits fig8/cowpea_vs_at.tsv --links $LNK --gene_table $P/VuSPL_gene_table.csv --out fig8/VuSPL_PPI
ls -lh fig8
