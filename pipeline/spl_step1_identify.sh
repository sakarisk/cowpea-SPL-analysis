#!/usr/bin/env bash
# spl_step1_identify.sh
# Step 1: find SBP-box (PF03110) proteins in cowpea + 4 comparison species,
# compare the cowpea hits with your 26-gene table, and write the 5-species
# protein set for the tree (Fig. 2a).
# Needs: hmmsearch (HMMER 3) and python3. Run on the login node or an interactive node.
#   bash spl_step1_identify.sh /path/to/VuSPL_gene_table.csv      (gene_table optional)
#   COWPEA_PEP=/path/to/other_annotation_proteins.faa bash spl_step1_identify.sh VuSPL_gene_table.csv

set -uo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
DL=$PROJ/assets/downloads
OUT=$PROJ/results/spl_step1
GENE_TABLE=${1:-}
mkdir -p "$OUT"/{hmm,seqs}

command -v hmmsearch >/dev/null 2>&1 || { echo "hmmsearch not found. Try: module load hmmer, conda install -c bioconda hmmer, or tell me what is installed."; exit 1; }

echo "== annotation README (confirm this is the v1.2 annotation you used)"
grep -iE 'name|version|description|identifier|synopsis' "$DL"/cowpea/README.*.yml | head -n 12

gunzip -c "$DL/pfam/PF03110.hmm.gz" > "$OUT/hmm/PF03110.hmm"
if grep -q '^GA ' "$OUT/hmm/PF03110.hmm"; then CUT="--cut_ga"; else CUT="-E 1e-5 --domE 1e-5"; fi
echo "hmmsearch threshold: $CUT"

# species tag -> protein fasta.gz
declare -A PEP=(
  [Vu]="${COWPEA_PEP:-$(ls "$DL"/cowpea/*protein_primary.faa.gz)}"   # override: COWPEA_PEP=/path/to/proteins.faa(.gz)
  [At]="$(ls "$DL"/species/arabidopsis_thaliana/*.pep.all.fa.gz)"
  [Os]="$(ls "$DL"/species/oryza_sativa/*.pep.all.fa.gz)"
  [Gm]="$(ls "$DL"/species/glycine_max/*.pep.all.fa.gz)"
  [Mt]="$(ls "$DL"/species/medicago_truncatula/*.pep.all.fa.gz)"
)

for sp in Vu At Os Gm Mt; do
  [ -s "${PEP[$sp]}" ] || { echo "protein file not found or empty for $sp: ${PEP[$sp]}"; exit 1; }
  zcat -f "${PEP[$sp]}" > "$OUT/seqs/$sp.faa"
  hmmsearch $CUT --noali --domtblout "$OUT/hmm/$sp.domtbl" -o /dev/null "$OUT/hmm/PF03110.hmm" "$OUT/seqs/$sp.faa"
  echo "$sp: $(grep -vc '^#' "$OUT/hmm/$sp.domtbl") domain hits"
done

python3 -I - "$OUT" "${GENE_TABLE}" <<'PY'
import sys, re, csv, os
out, gene_table = sys.argv[1], sys.argv[2]

def read_fasta(p):
    name, seq, hdr = None, [], {}
    for line in open(p):
        line = line.rstrip()
        if line.startswith(">"):
            if name: hdr[name] = ("".join(seq), desc)
            name, desc = line[1:].split()[0], line[1:]
            seq = []
        else:
            seq.append(line)
    if name: hdr[name] = ("".join(seq), desc)
    return hdr

def gene_of(sp, pid, desc):
    if sp == "Vu":                      # LIS: vigun.<...>.Vigun01g000100.1 -> strip transcript suffix
        return re.sub(r"\.\d+$", "", pid)
    m = re.search(r"gene:(\S+)", desc)  # Ensembl pep headers carry gene:<id>
    return m.group(1) if m else pid

allhits, summary = [], []
for sp in ["Vu", "At", "Os", "Gm", "Mt"]:
    seqs = read_fasta(f"{out}/seqs/{sp}.faa")
    best = {}                           # protein -> (evalue, start, end)
    for line in open(f"{out}/hmm/{sp}.domtbl"):
        if line.startswith("#"): continue
        f = line.split()
        pid, ev, s, e = f[0], float(f[12]), int(f[17]), int(f[18])
        if pid not in best or ev < best[pid][0]:
            best[pid] = (ev, s, e)
    # one protein per gene: longest
    bygene = {}
    for pid in best:
        seq, desc = seqs[pid]
        g = gene_of(sp, pid, desc)
        if g not in bygene or len(seq) > len(seqs[bygene[g]][0]):
            bygene[g] = pid
    summary.append((sp, len(best), len(bygene)))
    for g, pid in sorted(bygene.items()):
        ev, s, e = best[pid]
        allhits.append((sp, g, pid, len(seqs[pid][0]), ev, s, e, seqs[pid][0]))

with open(f"{out}/SBP_hits_all_species.tsv", "w") as o:
    o.write("species\tgene\tprotein\taa\tdomain_evalue\tdom_start\tdom_end\n")
    for h in allhits: o.write("\t".join(map(str, h[:7])) + "\n")
with open(f"{out}/SPL_5species.faa", "w") as o:
    for sp, g, pid, L, ev, s, e, seq in allhits:
        o.write(f">{sp}|{g}\n{seq}\n")

print("\nspecies  proteins_with_hit  genes")
for sp, n, g in summary: print(f"{sp:7s}  {n:17d}  {g}")
print("total genes in SPL_5species.faa:", len(allhits), "(legend says 152)")

if gene_table:
    rows = list(csv.DictReader(open(gene_table)))
    print("\ngene_table columns:", list(rows[0].keys()))
    norm = lambda x: (re.search(r"Vigun\d+[gG]\d+", x) or re.search(r".*", x)).group(0)
    vu = {norm(h[1]) for h in allhits if h[0] == "Vu"}
    ids = {norm(r["locus"]) for r in rows if "locus" in r}
    print("gene_table loci:", len(ids), " HMM cowpea genes:", len(vu), " shared:", len(vu & ids))
    print("in HMM hits but not in gene table:", sorted(vu - ids))
    print("in gene table but not in HMM hits:", sorted(ids - vu))
PY

echo; echo "Outputs in $OUT: SBP_hits_all_species.tsv, SPL_5species.faa"
