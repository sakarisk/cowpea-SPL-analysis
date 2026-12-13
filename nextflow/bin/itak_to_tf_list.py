#!/usr/bin/env python
"""Turn iTAK per-protein calls into gene-level TF and TR lists.
Usage: itak_to_tf_list.py <iTAK output dir> <output prefix> [VuSPL_gene_table.csv] [PlantTFDB locus list]"""
import sys, re, csv, collections
d, out = sys.argv[1], sys.argv[2]
gene_table = sys.argv[3] if len(sys.argv) > 3 else ""
ptfdb = sys.argv[4] if len(sys.argv) > 4 else ""
rx = re.compile(r".*\.(Vigun[0-9A-Za-z]+)(\..*)?$")

def locus(p):
    m = rx.match(p)
    return m.group(1) if m else p

calls = collections.defaultdict(lambda: collections.defaultdict(set))   # locus -> class -> families
n = 0
for line in open(d + "/tf_classification.txt"):
    if not line.strip() or line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 3:
        continue
    n += 1
    calls[locus(f[0])][f[2].strip()].add(f[1].strip())
classes = collections.Counter(c for g in calls for c in calls[g])
print(f"proteins with a call: {n}; genes: {len(calls)}; classes seen (genes): {dict(classes)}")

tf, tr = {}, {}
for g, c in calls.items():
    if "TF" in c:
        tf[g] = sorted(c["TF"])
    else:
        tr[g] = sorted(set().union(*c.values()))
multi = [g for g in tf if len(tf[g]) > 1]
print(f"TF genes: {len(tf)}; TR-only genes: {len(tr)}; TF genes with more than one family call: {len(multi)}")
fam = collections.Counter(x for g in tf for x in tf[g])
print("TF families (genes):", ", ".join(f"{k} {v}" for k, v in fam.most_common(30)))
famtr = collections.Counter(x for g in tr for x in tr[g])
print("TR families (genes):", ", ".join(f"{k} {v}" for k, v in famtr.most_common(10)))

def write(path, dic, label):
    with open(path, "w") as fh:
        fh.write("#locus\tfamily\tclass\n")
        for g in sorted(dic):
            fh.write(f"{g}\t{';'.join(dic[g])}\t{label}\n")
write(out + "_TF_list.txt", tf, "TF")
write(out + "_TR_list.txt", tr, "TR")
print("written:", out + "_TF_list.txt", "and", out + "_TR_list.txt")

if gene_table:
    loci = [r["locus"].strip() for r in csv.DictReader(open(gene_table)) if r.get("locus", "").strip()]
    print("SPL gene_table genes, iTAK call:")
    for l in loci:
        if l in tf:
            print(f"  {l}: TF {';'.join(tf[l])}")
        elif l in tr:
            print(f"  {l}: TR {';'.join(tr[l])}")
        else:
            print(f"  {l}: not called")
if ptfdb:
    ids = [l.split("\t")[0] for l in open(ptfdb) if l.strip() and not l.startswith("#")]
    a = sum(1 for g in ids if g in tf)
    b = sum(1 for g in ids if g in tr)
    print(f"PlantTFDB loci: {len(ids)}; called TF by iTAK {a}; TR only {b}; not called {len(ids) - a - b}")
    print("  PlantTFDB loci not called by iTAK (first 15):", [g for g in ids if g not in tf and g not in tr][:15])
