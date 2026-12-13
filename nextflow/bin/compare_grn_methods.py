#!/usr/bin/env python
"""GENIE3 versus GRNBoost2 for the SPL genes (overlap, and the regulator specificity test on both)."""
import os
import csv
import numpy as np
import pandas as pd
from scipy.stats import binom
P = os.environ.get("PROJ", os.getcwd())   # project folder (set by config.sh)
W = P + "/grn_results_itak"
topk, topt = 50, 200
spl = [r["locus"].strip() for r in csv.DictReader(open(P + "/assets/ref/VuSPL_gene_table.csv")) if r["locus"].strip()]
S = set(spl)
core = ["Vigun05g129400", "Vigun05g212300", "Vigun03g266100", "Vigun03g220600", "Vigun05g262100"]
gb = pd.read_csv(W + "/grnboost2/grnboost2_edges.tsv.gz", sep="\t", usecols=["regulator", "target", "importance"])
print(f"GRNBoost2 edges: {len(gb)}; targets {gb.target.nunique()}; regulators {gb.regulator.nunique()}")
gb["trank"] = gb.groupby("target")["importance"].rank(method="first", ascending=False)
top = gb[gb.trank <= topk]
g3r = pd.read_csv(W + "/final/VuSPL_as_target_top_regulators.csv")      # SPL as target: top regulators
g3t = pd.read_csv(W + "/final/VuSPL_as_regulator_top_targets.csv")      # SPL as regulator: top targets
n_reg = gb.regulator.nunique(); n_tg = gb.target.nunique()

ov_r, ov_t = [], []
for g in sorted(S & set(g3r.target)):
    a = set(g3r[g3r.target == g].regulator); b = set(top[top.target == g].regulator)
    ov_r.append(len(a & b))
for g in sorted(S & set(g3t.regulator)):
    a = set(g3t[g3t.regulator == g].target)
    sub = gb[gb.regulator == g].nlargest(topt, "importance")
    ov_t.append(len(a & set(sub.target)))
print(f"top-{topk} regulators of each SPL gene, shared between methods: mean {np.mean(ov_r):.1f} of {topk} (chance about {topk * topk / n_reg:.1f}); range {min(ov_r)} to {max(ov_r)}; genes: {len(ov_r)}")
print(f"top-{topt} targets of each SPL gene, shared between methods: mean {np.mean(ov_t):.1f} of {topt} (chance about {topt * topt / n_tg:.1f}); range {min(ov_t)} to {max(ov_t)}; genes: {len(ov_t)}")

nt = top.target.nunique()
spl_top = top[top.target.isin(S)]
n_spl = spl_top.target.nunique()
base = top.regulator.value_counts().rename("base")
k = spl_top.regulator.value_counts().rename("k")
res = pd.concat([base, k], axis=1).fillna(0)
res["p0"] = res.base / nt
res["expected"] = n_spl * res.p0
res["p"] = binom.sf(res.k - 1, n_spl, res.p0)
res = res.sort_values(["p", "k"], ascending=[True, False])
m = len(res); q = np.minimum.accumulate((res.p.values * m / np.arange(1, m + 1))[::-1])[::-1]
res["q"] = np.minimum(q, 1)
res["rank_gb"] = np.arange(1, m + 1)
res["is_SPL"] = res.index.isin(S)
g3 = pd.read_csv(W + "/final/SPL_regulator_specificity.csv").sort_values(["p_value", "spl_genes_with_regulator"], ascending=[True, False])
g3["rank_g3"] = np.arange(1, len(g3) + 1)
res = res.join(g3.set_index("regulator")[["rank_g3", "spl_genes_with_regulator", "itak_family"]].rename(columns={"spl_genes_with_regulator": "k_g3"}))
res.to_csv(W + "/final/SPL_regulator_specificity_grnboost2.csv", index_label="regulator")
print(f"GRNBoost2 specificity: {n_spl} SPL targets; regulators with q < 0.05: {(res.q < 0.05).sum()} (optimistic; the SPL genes are not independent)")
for N in (10, 15, 30):
    a = set(g3.regulator[:N]); b = set(res.index[:N])
    print(f"  top {N} by p-value in both methods: {len(a & b)} shared: {sorted(a & b)}")
print("GRNBoost2 top 15: regulator, SPL genes with it (GRNBoost2 / GENIE3), expected, GENIE3 rank, family, SPL?")
for g, r in res.head(15).iterrows():
    print(f"  {g}  {int(r.k)} / {'' if pd.isna(r.k_g3) else int(r.k_g3)}  {r.expected:.2f}  {'' if pd.isna(r.rank_g3) else int(r.rank_g3)}  {r.itak_family}  {'SPL' if r.is_SPL else ''}")
print("core five from GENIE3: GRNBoost2 rank, GENIE3 rank, SPL genes (GRNBoost2 / GENIE3)")
for g in core:
    if g in res.index:
        r = res.loc[g]; print(f"  {g}  {int(r.rank_gb)}  {int(r.rank_g3)}  {int(r.k)} / {int(r.k_g3)}  {r.itak_family}")
    else:
        print(f"  {g}  not in the GRNBoost2 edges")
