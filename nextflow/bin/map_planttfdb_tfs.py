#!/usr/bin/env python
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--tf_table", required=True)   # PlantTFDB table: TF_ID Gene_ID Family
ap.add_argument("--blast", required=True)
ap.add_argument("--gene_table", default="")
ap.add_argument("--out", required=True)
ap.add_argument("--min_pident", type=float, default=90)
ap.add_argument("--min_qcov", type=float, default=0.8)
a = ap.parse_args()

tf = pd.read_csv(a.tf_table, sep="\t", dtype=str)
if tf.shape[1] < 3:
    tf = pd.read_csv(a.tf_table, sep=r"\s+", dtype=str)
tf = tf.iloc[:, :3]
tf.columns = ["TF_ID", "Gene_ID", "Family"]

cols = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart", "qend", "evalue", "bitscore"]
b = pd.read_csv(a.blast, sep="\t", names=cols)
b["qseqid"] = b["qseqid"].astype(str).str.split().str[0]
b["qcov"] = (b.qend - b.qstart + 1) / b.qlen
best = (b.sort_values(["qseqid", "bitscore"], ascending=[True, False])
          .groupby("qseqid", as_index=False).head(1))

m = tf.merge(best, left_on="TF_ID", right_on="qseqid", how="left")
m["locus"] = m.sseqid.str.replace(r".*\.(Vigun[0-9A-Za-z]+)(\..*)?$", r"\1", regex=True)
ok = m[(m.pident >= a.min_pident) & (m.qcov >= a.min_qcov)]

print(f"PlantTFDB entries:               {len(tf)}")
print(f"entries with any BLAST hit:      {int(m.sseqid.notna().sum())}")
print(f"passing identity>={a.min_pident} and coverage>={a.min_qcov}: {len(ok)} entries -> {ok.locus.nunique()} unique loci")
print("identity of best hits (bins):")
print(pd.cut(m.pident.dropna(), [0, 80, 90, 95, 99, 100.01]).value_counts().sort_index().to_string())
conf = ok.groupby("locus").Family.nunique()
print(f"loci whose PlantTFDB entries disagree on family: {int((conf > 1).sum())}")
res = (ok.sort_values("bitscore", ascending=False).drop_duplicates("locus")
         [["locus", "Family", "TF_ID", "pident", "qcov"]])
with open(a.out + "_TF_list.txt", "w") as f:
    f.write("#locus\tfamily\tplanttfdb_id\tpident\tqcov\n")
    res.to_csv(f, sep="\t", index=False, header=False)
m[~m.index.isin(ok.index)].to_csv(a.out + "_unmapped.tsv", sep="\t", index=False)
print("TF families (mapped loci):")
print(res.Family.value_counts().head(15).to_string())
if a.gene_table:
    cat = pd.read_csv(a.gene_table)
    loci = [str(x).strip() for x in cat["locus"]]
    have = set(res.locus)
    miss = [l for l in loci if l not in have]
    print(f"gene_table (VuSPL) loci present in the TF list: {len(loci) - len(miss)} of {len(loci)}")
    if miss:
        print("  not in the TF list:", ", ".join(miss))
