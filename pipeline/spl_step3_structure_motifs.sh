#!/usr/bin/env bash
# spl_step3_structure_motifs.sh
# Step 3 (Fig. 2b): exon-intron structure and MEME motifs for the 26 VuSPL proteins.
# Uses the same annotation as step 1 (override with COWPEA_GFF / COWPEA_PEP if your pipeline annotation differs).
# Needs meme (install: conda install -c conda-forge -c bioconda meme) and python3.
#   COWPEA_GFF=assets/ref/<ann2 gff3.gz> bash spl_step3_structure_motifs.sh VuSPL_gene_table.csv   (gene_table optional)

set -uo pipefail
source "${SPL_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/config.sh}"   # sets PROJ, ENVS, SCRATCH (see README)
DL=$PROJ/assets/downloads
S1=$PROJ/results/spl_step1
OUT=$PROJ/results/spl_step3
GFF=${COWPEA_GFF:-$(ls "$DL"/cowpea/*gene_models_main.gff3.gz)}
mkdir -p "$OUT"

# 1. VuSPL protein set (the cowpea rows of step 1) -----------------------------
python3 -I - "$S1" "$OUT" <<'PY'
import sys
s1, out = sys.argv[1], sys.argv[2]
want = {}
for line in list(open(f"{s1}/SBP_hits_all_species.tsv"))[1:]:
    f = line.rstrip("\n").split("\t")
    if f[0] == "Vu": want[f[2]] = f[1]          # protein id -> gene id
name, seq, keep = None, [], {}
for line in open(f"{s1}/seqs/Vu.faa"):
    line = line.strip()
    if line.startswith(">"):
        if name in want: keep[name] = "".join(seq)
        name, seq = line[1:].split()[0], []
    else: seq.append(line)
if name in want: keep[name] = "".join(seq)
with open(f"{out}/VuSPL_proteins.faa", "w") as o:
    for p, s in keep.items(): o.write(f">{p.split('.')[-2]}\n{s}\n")
with open(f"{out}/protein_ids.txt", "w") as o:
    for p in keep: o.write(p + "\n")
print("VuSPL proteins:", len(keep))
PY

# 2. Exon-intron / UTR / CDS table from the GFF3 for exactly those transcripts -----
python3 -I - "$GFF" "$OUT" "${1:-}" <<'PY'
import sys, gzip, re
gff, out = sys.argv[1], sys.argv[2]
gene_table = sys.argv[3] if len(sys.argv) > 3 else ""
ids = {l.strip() for l in open(f"{out}/protein_ids.txt")}
op = gzip.open if gff.endswith(".gz") else open
rows, mrna = [], {}
for l in op(gff, "rt"):
    if l.startswith("#"): continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9: continue
    a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    if f[2] == "mRNA" and a.get("ID") in ids:
        mrna[a["ID"]] = (f[0], f[6], int(f[3]), int(f[4]))
    elif f[2] in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR"):
        for p in a.get("Parent", "").split(","):
            if p in ids: rows.append((p, f[2], int(f[3]), int(f[4])))
# this GFF may carry CDS and UTR but no exon features: build exons by merging touching CDS/UTR segments
bytx = {}
for p, ft, s, e in rows: bytx.setdefault(p, {}).setdefault(ft, []).append((s, e))
synth = 0
for p, d in bytx.items():
    if "exon" in d: continue
    iv = sorted(d.get("CDS", []) + d.get("five_prime_UTR", []) + d.get("three_prime_UTR", []))
    merged = []
    for s, e in iv:
        if merged and s <= merged[-1][1] + 1: merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else: merged.append((s, e))
    rows += [(p, "exon", s, e) for s, e in merged]; synth += 1
if synth: print("exons built from CDS+UTR for", synth, "transcripts (no exon features in GFF)")
with open(f"{out}/VuSPL_gene_structure.tsv", "w") as o:
    o.write("transcript\tchrom\tstrand\tmrna_start\tmrna_end\tfeature\tstart\tend\n")
    for p, ft, s, e in sorted(rows):
        c = mrna.get(p, ("?", "?", 0, 0))
        o.write(f"{p}\t{c[0]}\t{c[1]}\t{c[2]}\t{c[3]}\t{ft}\t{s}\t{e}\n")
missing = ids - set(mrna)
print("transcripts found in GFF:", len(mrna), "of", len(ids))
if missing: print("NOT FOUND in GFF (ID mismatch):", sorted(missing)[:5], "...")
ex = {}
for p, ft, s, e in rows:
    if ft == "exon": ex[p] = ex.get(p, 0) + 1
print("exons per gene (min/max):", min(ex.values(), default=0), max(ex.values(), default=0))
if gene_table:
    import csv
    g = lambda x: (re.search(r"Vigun\d+[gG]\d+", x) or re.search(r".*", x)).group(0)
    mine = {g(p): n for p, n in ex.items()}
    cds = {}
    for p, ft, s_, e_ in rows:
        if ft == "CDS": cds[g(p)] = cds.get(g(p), 0) + 1
    bad = [(r["VuSPL"], r["locus"], "gene_table", r["n_exons"].strip(), "gff_exons", mine.get(g(r["locus"])), "gff_CDS_segments", cds.get(g(r["locus"])))
           for r in csv.DictReader(open(gene_table)) if str(mine.get(g(r["locus"]))) != r["n_exons"].strip()]
    same_cds = sum(1 for b in bad if str(b[7]) == b[3])
    print("(if the gene table counts coding exons only, the CDS-segment number should match it)")
    print("gene_table n_exons differing from GFF-derived:", len(bad), "; of these, matching the CDS-segment count:", same_cds)
    for b in bad: print("  ", *b)
PY

# 3. MEME on the 26 proteins ---------------------------------------------------------------
if command -v meme >/dev/null 2>&1; then
  rm -rf "$OUT/meme_out"
  meme "$OUT/VuSPL_proteins.faa" -protein -oc "$OUT/meme_out" -mod anr -nmotifs 10 -minw 6 -maxw 50 -evt 0.05 -nostatus
  echo "MEME done: $OUT/meme_out/meme.xml"
else
  echo "meme not found: conda install -c conda-forge -c bioconda meme   (then re-run this script)"
fi
echo "Outputs in $OUT: VuSPL_proteins.faa, VuSPL_gene_structure.tsv, meme_out/"
