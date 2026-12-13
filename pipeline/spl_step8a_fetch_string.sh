#!/bin/bash
# Run on the LOGIN node (needs internet). Downloads Arabidopsis STRING v12 files once.
set -euo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
D=$P/assets/string_at
mkdir -p "$D"; cd "$D"
B=https://stringdb-downloads.org/download
for f in protein.links.detailed.v12.0/3702.protein.links.detailed.v12.0.txt.gz \
         protein.sequences.v12.0/3702.protein.sequences.v12.0.fa.gz \
         protein.info.v12.0/3702.protein.info.v12.0.txt.gz; do
  b=$(basename "$f"); [ -s "$b" ] || wget -q --show-progress "$B/$f" -O "$b"
done
ls -lh "$D"
zcat 3702.protein.sequences.v12.0.fa.gz | grep -c '>'
echo "cowpea proteome candidates in assets/ref:"
ls -lh $P/assets/ref | grep -Ei 'pep|prot|\.faa|aa\.fa' || ls -lh $P/assets/ref
