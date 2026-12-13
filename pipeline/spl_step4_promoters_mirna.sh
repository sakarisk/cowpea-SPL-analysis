#!/usr/bin/env bash
# Step 4 (Fig. 3): 2-kb promoter cis-elements + miR156/157 target sites for the 26 VuSPLs.
# Run from anywhere:  bash spl_step4_promoters_mirna.sh [VuSPL_gene_table.csv]
# Optional env vars:
#   COWPEA_MIRNA=/path/to/Vigna_unguiculata_mature.fa   (PmiREN mature miRNAs; else Arabidopsis fallback)
#   PMIREN_TARGETS=/path/to/pmiren_cowpea_targets.txt   (any text file listing PmiREN-predicted Vigun gene IDs)
set -euo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
REF=$PROJ/assets/ref
GENE_TABLE=${1:-$PROJ/VuSPL_gene_table.csv}
GFF=$REF/vigun.IT97K-499-35.gnm1.ann2.FD7K.gene_models_main.gff3.gz
GENOME=$REF/vigun.IT97K-499-35.gnm1.genome.fa
[ -f "$GENOME" ] || GENOME=$(ls "$REF"/*genome*.fa* | head -1)
OUT=$PROJ/results/spl_step4; SEND=$PROJ/send
HERE=$(cd "$(dirname "$0")" && pwd)
MIR=${COWPEA_MIRNA:-$(ls "$PROJ"/assets/downloads/*/*mature*.fa* 2>/dev/null | head -1 || true)}
ARGS=(--gff "$GFF" --genome "$GENOME" --gene_table "$GENE_TABLE" --out "$OUT")
[ -n "${MIR:-}" ] && [ -f "$MIR" ] && ARGS+=(--mirna "$MIR") || echo "NOTE: no mature-miRNA FASTA found; using Arabidopsis miR156a/miR157a fallback"
[ -n "${PMIREN_TARGETS:-}" ] && [ -f "$PMIREN_TARGETS" ] && ARGS+=(--pmiren "$PMIREN_TARGETS") || echo "NOTE: no PmiREN target list; in_PmiREN column will be NA"
mkdir -p "$OUT" "$SEND"
python3 "$HERE/spl_step4_promoters_mirna.py" "${ARGS[@]}" 2>&1 | tee "$OUT/step4.log"
cp "$OUT/VuSPL_cis_counts.csv"      "$SEND/fig3a_VuSPL_cis_counts_2kb.csv"
cp "$OUT/VuSPL_cis_dictionary.csv"  "$SEND/fig3a_cis_motif_dictionary.csv"
cp "$OUT/VuSPL_promoters_2kb.fa"    "$SEND/fig3a_VuSPL_promoters_2kb.fa"
cp "$OUT/VuSPL_miRNA_sites.csv"     "$SEND/fig3b_VuSPL_miR156_157_sites.csv"
cp "$OUT/step4.log"                 "$SEND/fig3_step4.log"
echo "copied to $SEND: fig3a_*, fig3b_*, fig3_step4.log"
