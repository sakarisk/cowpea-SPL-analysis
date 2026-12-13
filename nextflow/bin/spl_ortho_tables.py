#!/usr/bin/env python
"""Tables for the SPL orthology figures: copy numbers, family FASTA, best/reciprocal hits."""
import argparse, csv, io, os, re, subprocess, sys
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--tsv", required=True)
ap.add_argument("--gene_table", required=True)
ap.add_argument("--in_dir", required=True)
ap.add_argument("--wd", required=True)
ap.add_argument("--blast_dir", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--cow", default="Vigna_unguiculata_paper_build")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

cat = pd.read_csv(a.gene_table, dtype=str)
loci = [x.strip() for x in cat["locus"].dropna()]
order = {l: i for i, l in enumerate(loci)}
label = {l: l for l in loci}
for c in cat.columns:
    if c == "locus":
        continue
    vals = cat[c].astype(str).str.strip()
    if vals.str.match(r"^VuSPL\d+").mean() > 0.5:
        label = {l.strip(): v for l, v in zip(cat["locus"].astype(str), vals)}
        print("label column:", c)
        break
else:
    print("no VuSPL label column in the gene_table; using locus IDs as labels")
rx = {l: re.compile(r"(?<![A-Za-z0-9])" + re.escape(l) + r"(?![A-Za-z0-9])") for l in loci}

def locus_of(g):
    p = g.rsplit(".", 2)
    return p[1] if len(p) == 3 and p[2].isdigit() else g
def tidy(x):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", x)
def gshort(g):
    return re.sub(r"^.*\.(?:gnm\d+|ann\d+)(?:\.[A-Za-z0-9]{4})?\.", "", g)
def pretty(sp):
    return sp.replace("_paper_build", "").replace("_", " ")

rd = csv.reader(open(a.tsv), delimiter="\t")
species = next(rd)[1:]
if a.cow not in species:
    sys.exit(f"{a.cow} not among OrthoFinder species: {species}")
species = [a.cow] + [s for s in species if s != a.cow]
spl = {}
for r in rd:
    cells = {sp: [g.strip() for g in c.split(",") if g.strip()] for sp, c in zip(open(a.tsv).readline().rstrip("\n").split("\t")[1:], r[1:])}
    hits = {}
    for g in cells.get(a.cow, []):
        for l in loci:
            if rx[l].search(g):
                hits.setdefault(l, []).append(g)
    if hits:
        spl[r[0]] = (cells, hits)
if not spl:
    sys.exit("no SPL orthogroups found")
ogs = sorted(spl, key=lambda og: min(order[l] for l in spl[og][1]))
print(f"{len(ogs)} SPL orthogroups; sizes:", {og: sum(len(v) for v in spl[og][0].values()) for og in ogs})

def sp_short(sp):
    t = sp.split("_")
    return t[0][0] + t[1][0] if len(t) > 1 else sp[:2]
shorts = {sp: sp_short(sp) for sp in species}
if len(set(shorts.values())) < len(species):
    shorts = {sp: sp for sp in species}

# 1. gene counts per orthogroup and species (cowpea counted by locus)
rows = []
for og in ogs:
    cells, hits = spl[og]
    ordered = sorted(hits, key=order.get)
    row = {"orthogroup": og, "vuspl_loci": ";".join(ordered),
           "vuspl_labels": ";".join(label[l] for l in ordered)}
    for sp in species:
        g = cells.get(sp, [])
        row[sp] = len({locus_of(x) for x in g}) if sp == a.cow else len(g)
    rows.append(row)
cnt = pd.DataFrame(rows)
cnt.to_csv(os.path.join(a.out, "SPL_orthogroup_gene_counts.csv"), index=False)
print(cnt[["orthogroup", "vuspl_labels"] + species].to_string(index=False))

# 2. family FASTA (one isoform per cowpea gene) and tip map
def read_fasta(p):
    d, h, s = {}, None, []
    for line in open(p):
        if line.startswith(">"):
            if h:
                d[h] = "".join(s)
            h, s = line[1:].strip().split()[0], []
        else:
            s.append(line.strip())
    if h:
        d[h] = "".join(s)
    return d
seqs = {sp: read_fasta(os.path.join(a.in_dir, sp + ".faa")) for sp in species}
tips, seen = [], set()
with open(os.path.join(a.out, "spl_family.faa"), "w") as fa:
    for og in ogs:
        cells, hits = spl[og]
        for sp in species:
            genes = cells.get(sp, [])
            if sp == a.cow:
                best = {}
                for g in genes:
                    l = locus_of(g)
                    if l not in best or len(seqs[sp].get(g, "")) > len(seqs[sp].get(best[l], "")):
                        best[l] = g
                genes = list(best.values())
            for g in genes:
                s = seqs[sp].get(g, "").replace("*", "")
                if len(s) < 30:
                    continue
                if sp == a.cow:
                    l = locus_of(g)
                    lab = label.get(l, l)
                    tip = tidy(f"{shorts[sp]}_{lab}_{l}" if l in label else f"{shorts[sp]}_{l}")
                    disp, isv = lab, int(l in label)
                else:
                    l, lab, isv = "", "", 0
                    tip, disp = tidy(f"{shorts[sp]}_{gshort(g)}"), gshort(g)
                base, k = tip, 2
                while tip in seen:
                    tip = f"{base}_{k}"; k += 1
                seen.add(tip)
                fa.write(f">{tip}\n")
                for i in range(0, len(s), 80):
                    fa.write(s[i:i + 80] + "\n")
                tips.append(dict(tip=tip, species=pretty(sp), species_short=shorts[sp], gene_id=g,
                                 locus=l, label=lab, display=disp, orthogroup=og, is_vuspl=isv))
tm = pd.DataFrame(tips)
tm.to_csv(os.path.join(a.out, "tip_map.csv"), index=False)
print("family FASTA sequences per species:", tm.groupby("species").size().to_dict())

# 3. best and reciprocal best hits from the existing mmseqs searches
BCOLS = ["q", "t", "fident", "alnlen", "mm", "go", "qs", "qe", "ts", "te", "evalue", "bits"]
def filt(path, ids):
    tmp = os.path.join(a.out, "_ids.tmp")
    with open(tmp, "w") as f:
        f.write("\n".join(sorted(ids)) + "\n")
    out = subprocess.run(["awk", "-F", "\t", "NR==FNR{q[$1]=1;next} ($1 in q)", tmp, path],
                         capture_output=True, text=True, check=True).stdout
    if not out.strip():
        return pd.DataFrame(columns=BCOLS)
    return pd.read_csv(io.StringIO(out), sep="\t", names=BCOLS, dtype={"q": str, "t": str})

spf, sqf = os.path.join(a.wd, "SpeciesIDs.txt"), os.path.join(a.wd, "SequenceIDs.txt")
if not (os.path.exists(spf) and os.path.exists(sqf)):
    sys.exit("SpeciesIDs.txt / SequenceIDs.txt not found in the OrthoFinder working directory")
spids = {}
for line in open(spf):
    if ":" in line:
        i, nm = line.split(":", 1)
        spids[i.strip()] = os.path.splitext(nm.strip())[0]
cow_i = next((i for i, n in spids.items() if n == a.cow), None)
if cow_i is None:
    sys.exit(f"{a.cow} not in SpeciesIDs.txt: {spids}")
int2name = {}
for line in open(sqf):
    if ": " in line:
        k, v = line.rstrip("\n").split(": ", 1)
        int2name[k] = v.split()[0]
fwd = {k: locus_of(nm) for k, nm in int2name.items() if k.split("_")[0] == cow_i and locus_of(nm) in order}
print(f"cowpea sequences of the gene_table loci: {len(fwd)} ({len(set(fwd.values()))} loci)")
gene2og = {(sp, g): og for og in ogs for sp in species for g in spl[og][0].get(sp, [])}
loc2og = {l: og for og in ogs for l in spl[og][1]}

out_rows = []
for j, sp in spids.items():
    if j == cow_i:
        continue
    ff = os.path.join(a.blast_dir, f"Blast{cow_i}_{j}.txt")
    rf = os.path.join(a.blast_dir, f"Blast{j}_{cow_i}.txt")
    if not (os.path.exists(ff) and os.path.exists(rf)):
        print("WARNING: missing search files for", sp)
        continue
    f = filt(ff, set(fwd))
    best = {}
    for q, t, fid, ev, bits in zip(f.q, f.t, f.fident, f.evalue, f.bits):
        l = fwd[q]
        if l not in best or bits > best[l][3]:
            best[l] = (t, fid, ev, bits)
    r = filt(rf, {v[0] for v in best.values()})
    rbest = {}
    for q, t, bits in zip(r.q, r.t, r.bits):
        if q not in rbest or bits > rbest[q][1]:
            rbest[q] = (t, bits)
    for l in loci:
        if l in best:
            t, fid, ev, bits = best[l]
            tname = int2name.get(t, t)
            rb = rbest.get(t)
            recip = int(rb is not None and locus_of(int2name.get(rb[0], "")) == l)
            og_l = loc2og.get(l)
            same = int(og_l is not None and gene2og.get((sp, tname)) == og_l)
            out_rows.append(dict(locus=l, label=label[l], species=sp, best_hit=tname,
                                 pident=round(100 * float(fid), 1), bits=bits, evalue=ev,
                                 reciprocal=recip, same_orthogroup=same))
        else:
            out_rows.append(dict(locus=l, label=label[l], species=sp, best_hit="", pident=float("nan"),
                                 bits=float("nan"), evalue=float("nan"), reciprocal=0, same_orthogroup=0))
bh = pd.DataFrame(out_rows)
bh.to_csv(os.path.join(a.out, "SPL_best_hits_RBH.csv"), index=False)
print("reciprocal best hits per species (of", len(loci), "loci):")
print(bh.groupby("species")["reciprocal"].sum().to_string())
print("tables written to", a.out)
