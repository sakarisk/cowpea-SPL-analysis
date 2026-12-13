#!/usr/bin/env python3
"""
Step 4 for Fig. 3: 2-kb promoters + cis-element counts, and miR156/157 target sites.
Pure standard library (no biopython, no bedtools).

Usage (see spl_step4_promoters_mirna.sh for the cluster wrapper):
  python3 spl_step4_promoters_mirna.py --gff ann2.gff3.gz --genome genome.fa \
      --gene_table VuSPL_gene_table.csv --mirna mature.fa --out results/spl_step4 \
      [--pmiren pmiren_targets.txt] [--threshold 5.0]

Method notes (keep these in the manuscript Methods):
 * Promoter = 2,000 bp immediately upstream of the transcript start (5'-most
   mRNA coordinate, strand aware) of the primary transcript, clipped at
   chromosome ends (actual length recorded).
 * Cis-elements = exact/IUPAC consensus scan of BOTH strands with a 28-motif
   dictionary below. This is NOT PlantCARE itself; counts will differ a little.
   promoters.fa is written so the same sequences can be submitted to PlantCARE.
 * miRNA targets = ungapped scan of every spliced transcript of each VuSPL
   locus. Penalties: mismatch 1, G:U wobble 0.5, doubled in the seed
   (miRNA positions 2-13), psRNATarget-like. Gaps are NOT allowed, so a few
   gapped psRNATarget sites can be missed or scored higher.
"""
import argparse, csv, gzip, os, re, sys
from collections import defaultdict, OrderedDict

# ---------------- cis-element dictionary: name -> (IUPAC consensus, category)
MOTIFS = OrderedDict([
 # light
 ("G-box",        ("CACGTG", "light")),
 ("GT1-motif",    ("GGTTAA", "light")),
 ("Box 4",        ("ATTAAT", "light")),
 ("I-box",        ("GATAAGR", "light")),
 ("GATA-motif",   ("GATAGG", "light")),
 ("TCT-motif",    ("TCTTAC", "light")),
 ("AE-box",       ("AGAAACAA", "light")),
 ("MRE",          ("AACCTAA", "light")),
 ("Sp1",          ("GGGCGG", "light")),
 ("ACE",          ("ACGTGGA", "light")),
 # hormone
 ("ABRE",         ("ACGTG", "hormone")),
 ("TGA-element",  ("AACGAC", "hormone")),
 ("AuxRR-core",   ("GGTCCAT", "hormone")),
 ("TCA-element",  ("TCAGAAGAGG", "hormone")),
 ("P-box",        ("CCTTTTG", "hormone")),
 ("GARE-motif",   ("TCTGTTG", "hormone")),
 ("TATC-box",     ("TATCCCA", "hormone")),
 ("CGTCA-motif",  ("CGTCA", "hormone")),
 ("TGACG-motif",  ("TGACG", "hormone")),
 ("ERE",          ("ATTTTAAA", "hormone")),
 # stress
 ("ARE",          ("AAACCA", "stress")),
 ("MBS",          ("CAACTG", "stress")),
 ("LTR",          ("CCGAAA", "stress")),
 ("TC-rich repeats", ("ATTCTCTAAC", "stress")),
 ("HSE",          ("NGAANNTTCN", "stress")),
 ("W-box",        ("TTGACY", "stress")),
 ("DRE/CRT core", ("CCGAC", "stress")),
 # development
 ("RY-element",   ("CATGCATG", "development")),
])
IUPAC = {"A":"A","C":"C","G":"G","T":"T","R":"[AG]","Y":"[CT]","S":"[CG]","W":"[AT]",
         "K":"[GT]","M":"[AC]","N":"[ACGT]"}
COMP = str.maketrans("ACGTRYSWKMNacgtn", "TGCAYRSWMKNtgcan")
def rc(s): return s.translate(COMP)[::-1]
def rx(cons): return re.compile("(?=(" + "".join(IUPAC[c] for c in cons) + "))")

# ---------------- helpers
def opener(p): return gzip.open(p, "rt") if p.endswith(".gz") else open(p)

def read_fasta(path, want=None):
    seqs, name, buf = {}, None, []
    with opener(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None and (want is None or name in want): seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
        if name is not None and (want is None or name in want): seqs[name] = "".join(buf).upper()
    return seqs

def parse_gff(path):
    genes, mrna, feats = {}, {}, defaultdict(list)
    with opener(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip(): continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9: continue
            attr = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv)
            if c[2] == "gene": genes[attr["ID"]] = (c[0], int(c[3]), int(c[4]), c[6])
            elif c[2] in ("mRNA", "transcript"):
                mrna[attr["ID"]] = dict(chrom=c[0], start=int(c[3]), end=int(c[4]), strand=c[6], gene=attr.get("Parent", ""))
            elif c[2] in ("CDS", "five_prime_UTR", "three_prime_UTR", "exon"):
                for p in attr.get("Parent", "").split(","): feats[p].append((c[2], int(c[3]), int(c[4])))
    return genes, mrna, feats

def locus_of(tid):
    m = re.search(r"(Vigun\d+g\d+)", tid); return m.group(1) if m else tid

def splice(tid, m, feats, genome):
    """spliced mRNA (5'->3') from CDS+UTR blocks; returns seq, cds_start, cds_end (0-based half-open on the mRNA)"""
    blocks = sorted({(s, e) for t, s, e in feats[tid] if t in ("CDS", "five_prime_UTR", "three_prime_UTR")})
    if not blocks: return None
    merged = []
    for s, e in blocks:
        if merged and s <= merged[-1][1] + 1: merged[-1][1] = max(merged[-1][1], e)
        else: merged.append([s, e])
    chrom = genome[m["chrom"]]
    plus = m["strand"] == "+"
    coords = [g for s, e in merged for g in range(s, e + 1)]
    seq = "".join(chrom[g-1] for g in coords)
    if not plus: seq, coords = rc(seq), coords[::-1]
    cds = [(s, e) for t, s, e in feats[tid] if t == "CDS"]
    if not cds: return seq, None, None
    lo, hi = min(s for s, e in cds), max(e for s, e in cds)
    if plus: a, b = coords.index(lo), coords.index(hi) + 1
    else:    a, b = coords.index(hi), coords.index(lo) + 1
    return seq, a, b

# ---------------- miRNA scoring
PAIR = {("A","T"):0.0,("T","A"):0.0,("G","C"):0.0,("C","G"):0.0,("G","T"):0.5,("T","G"):0.5}
def score_window(mir, tseg_rc):
    """mir 5'->3' ; tseg_rc = reverse complement of target window... we pair mir[i] with its partner:
    partner of mir[i] on the target (read 3'->5') is tseg[::-1][i]."""
    s, strs, sym, tgt = 0.0, [], [], []
    for i, (m, t) in enumerate(zip(mir, tseg_rc)):
        # miRNA base m pairs with target base t when (m,t) are Watson-Crick complements or G:U
        wc = {("A","T"),("T","A"),("G","C"),("C","G")}
        mm = m.replace("U","T")
        if (mm, t) in wc: sym.append("|"); w = 0.0
        elif (mm, t) in {("G","T"),("T","G")}: sym.append(":"); w = 0.5
        else: sym.append(" "); w = 1.0
        if 1 <= i <= 12: w *= 2.0       # seed = miRNA positions 2-13
        s += w
    return s, "".join(sym)

def scan_transcript(mir, seq, thr):
    mir = mir.upper().replace("U", "T"); L = len(mir)
    best = None
    for i in range(0, len(seq) - L + 1):
        tseg = seq[i:i+L][::-1]            # target read 3'->5' lines up with miRNA 5'->3'
        s, sym = score_window(mir, tseg)
        if s <= thr and (best is None or s < best[0]): best = (s, i, sym, seq[i:i+L])
    return best

def region(i, L, cds_a, cds_b):
    if cds_a is None: return "NA"
    mid = i + L / 2
    return "5UTR" if mid < cds_a else ("CDS" if mid < cds_b else "3UTR")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", required=True); ap.add_argument("--genome", required=True)
    ap.add_argument("--gene_table", required=True); ap.add_argument("--mirna", default=None)
    ap.add_argument("--out", required=True); ap.add_argument("--pmiren", default=None)
    ap.add_argument("--threshold", type=float, default=5.0); ap.add_argument("--promoter", type=int, default=2000)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)

    cat = list(csv.DictReader(open(a.gene_table)))
    loci = [(r["VuSPL"], r["locus"]) for r in cat]
    genes, mrna, feats = parse_gff(a.gff)
    by_locus = defaultdict(list)
    for tid, m in mrna.items(): by_locus[locus_of(tid)].append(tid)
    missing = [l for _, l in loci if l not in by_locus]
    if missing: sys.exit("loci missing from GFF: %s" % missing)
    chroms = {mrna[t]["chrom"] for _, l in loci for t in by_locus[l]}
    genome = read_fasta(a.genome, chroms)
    print("chromosomes loaded:", sorted(chroms))

    # ---- promoters
    def primary(l):  # longest CDS transcript, ties -> lowest id
        def cdslen(t): return sum(e-s+1 for ty, s, e in feats[t] if ty == "CDS")
        return sorted(by_locus[l], key=lambda t: (-cdslen(t), t))[0]
    prom = {}
    with open(os.path.join(a.out, "VuSPL_promoters_2kb.fa"), "w") as fa:
        for name, l in loci:
            t = primary(l); m = mrna[t]; chrom = genome[m["chrom"]]
            if m["strand"] == "+":
                s0, e0 = max(1, m["start"] - a.promoter), m["start"] - 1; seq = chrom[s0-1:e0]
            else:
                s0, e0 = m["end"] + 1, min(len(chrom), m["end"] + a.promoter); seq = rc(chrom[s0-1:e0])
            prom[name] = (l, seq); fa.write(">%s_%s promoter_%dbp %s:%d-%d(%s)\n%s\n" % (name, l, len(seq), m["chrom"], s0, e0, m["strand"], seq))
    print("promoters written; lengths:", {n: len(s) for n, (l, s) in prom.items()})

    # ---- cis-elements
    comp = {k: (rx(v[0]), v[1]) for k, v in MOTIFS.items()}
    long_rows, counts = [], {}
    for name, (l, seq) in prom.items():
        counts[name] = {}
        for mname, (rg, catg) in comp.items():
            hits = [(m.start(), "+") for m in rg.finditer(seq)] + [(len(seq) - m.start() - len(m.group(1)), "-") for m in rg.finditer(rc(seq))]
            counts[name][mname] = len(hits)
            for pos, st in hits: long_rows.append([name, l, mname, catg, pos - len(seq), st])
    with open(os.path.join(a.out, "VuSPL_cis_elements_long.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["VuSPL","locus","element","category","pos_rel_to_TSS","strand"]); w.writerows(long_rows)
    with open(os.path.join(a.out, "VuSPL_cis_counts.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["VuSPL","locus","prom_len"] + list(MOTIFS))
        for name, (l, seq) in prom.items(): w.writerow([name, l, len(seq)] + [counts[name][k] for k in MOTIFS])
    with open(os.path.join(a.out, "VuSPL_cis_dictionary.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["element","IUPAC_consensus","category"]); [w.writerow([k, v[0], v[1]]) for k, v in MOTIFS.items()]

    # ---- miRNA
    FALLBACK = {"ath-miR156a": "TGACAGAAGAGAGTGAGCAC", "ath-miR157a": "TTGACAGAAGATAGAGAGCAC"}
    mirs = {}
    if a.mirna:
        for k, v in read_fasta(a.mirna).items():
            if re.search(r"mir-?15[67]", k, re.I): mirs[k] = v.replace("U", "T")
    if not mirs: print("WARNING: no miR156/157 in --mirna; using Arabidopsis miR156a/miR157a fallback"); mirs = FALLBACK
    print("miRNAs scanned:", list(mirs))
    pm = set()
    if a.pmiren:
        pm = set(re.findall(r"Vigun\d+g\d+", open(a.pmiren).read()))
    rows = []
    for name, l in loci:
        best_by_fam = {}
        for tid in by_locus[l]:
            r = splice(tid, mrna[tid], feats, genome)
            if r is None: continue
            seq, ca, cb = r
            for mn, ms in mirs.items():
                fam = "miR157" if "157" in mn else "miR156"
                b = scan_transcript(ms, seq, a.threshold)
                if b is None: continue
                if fam not in best_by_fam or b[0] < best_by_fam[fam][0]:
                    best_by_fam[fam] = (b[0], b[1], b[2], b[3], mn, ms, tid, region(b[1], len(ms), ca, cb))
        for fam, (s, i, sym, tseg, mn, ms, tid, reg) in best_by_fam.items():
            rows.append([name, l, tid, fam, mn, round(s, 2), i + 1, reg, ms.upper(), sym, tseg[::-1], "NA" if not a.pmiren else int(l in pm)])
    with open(os.path.join(a.out, "VuSPL_miRNA_sites.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["VuSPL","locus","transcript","family","miRNA","expectation","site_start_on_transcript","region",
                    "miRNA_5to3","pairing","target_3to5_aligned","in_PmiREN"])
        w.writerows(rows)
    tg = sorted({r[0] for r in rows}, key=lambda x: int(x[5:]))
    print("targeted VuSPLs (E <= %.1f): %d -> %s" % (a.threshold, len(tg), tg))
    # sanity check: canonical site
    chk = [r for r in rows if r[1] == "Vigun01g122900"]
    print("sanity (VuSPL2, Vigun01g122900):", [(r[3], r[5], r[7]) for r in chk],
          "(earlier pipeline: miR156a E=1.0 at GTGCTCTCTCTTCTGTCAA)")

if __name__ == "__main__":
    main()
