#!/bin/bash
# Run on the LOGIN NODE (needs internet). Searches ENA for cowpea small-RNA / degradome / miRNA runs and checks PRJNA1246982.
OUT=send; mkdir -p "$OUT"
F="study_accession,experiment_accession,run_accession,library_strategy,library_source,library_selection,instrument_model,read_count,sample_alias,scientific_name,study_title,first_public"
q() { curl -sG "https://www.ebi.ac.uk/ena/portal/api/search" --data-urlencode "result=read_run" --data-urlencode "query=$1" --data-urlencode "fields=$F" --data-urlencode "format=tsv" --data-urlencode "limit=0"; }
q 'tax_tree(3917) AND (library_strategy="miRNA-Seq" OR library_strategy="ncRNA-Seq")' > "$OUT/ena_cowpea_miRNAseq_ncRNAseq.tsv"
q 'tax_tree(3917) AND (study_title="*degradome*" OR study_title="*small RNA*" OR study_title="*sRNA*" OR study_title="*PARE*" OR study_title="*microRNA*")' > "$OUT/ena_cowpea_title_smallRNA_degradome.tsv"
q 'study_accession="PRJNA1246982"' > "$OUT/ena_PRJNA1246982_runs.tsv"
for f in "$OUT"/ena_*.tsv; do echo "$f: $(($(wc -l < "$f")-1)) runs"; done
echo "--- studies found ---"
cat "$OUT"/ena_cowpea_*.tsv | grep -v '^study_accession' | cut -f1,4,10,11 | sort | uniq -c | sort -rn | head -30
echo "--- PRJNA1246982 ---"; cut -f3,4,5,8,9,11 "$OUT/ena_PRJNA1246982_runs.tsv" | head
