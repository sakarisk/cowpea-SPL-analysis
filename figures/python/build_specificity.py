#!/usr/bin/env python3
"""Rebuild data/SPL_regulator_specificity_grnboost2.csv from GRNBoost2 edges.
usage: python3 build_specificity.py GRN_DIR     (GRN_DIR holds grnboost2_edges.tsv.gz, regulators.txt, and optionally the GENIE3 VuSPL_as_target_top_regulators.csv)
Method: top 50 regulators per target by importance; base = a regulator's count over all targets; k = its count over the
VuSPL gene-table targets; p = upper-tail Binomial(K, base/N) P(X >= k), 1 if k = 0 (as in bin/spl_regulator_specificity.R); q = Benjamini-Hochberg; rank_gb = rank by p.
This reproduces the structure of the earlier HISAT2 table (sum(base) = 50 x targets, sum(k) = 50 x VuSPL targets).
itak_family is carried over from data_hisat2/SPL_regulator_specificity_grnboost2.csv."""
import sys, os, pandas as pd, numpy as np
from scipy import stats
G = sys.argv[1]
f = lambda n: os.path.join(G, n)
e = pd.read_csv(f('grnboost2_edges.tsv.gz'), sep='\t')
loci = set(pd.read_csv('data/VuSPL_gene_table.csv').locus)
old = pd.read_csv('data_hisat2/SPL_regulator_specificity_grnboost2.csv')
regs = [l.strip() for l in open(f('regulators.txt')) if l.strip()]
top = e.sort_values(['target', 'importance'], ascending=[True, False]).groupby('target').head(50)
N = top.target.nunique(); vt = set(top.target) & loci; K = len(vt)
d = pd.DataFrame(index=pd.Index(regs, name='regulator'))
d['base'] = top.groupby('regulator').size().reindex(d.index).fillna(0).astype(int)
d['k'] = top[top.target.isin(vt)].groupby('regulator').size().reindex(d.index).fillna(0)
d['p0'] = d.base / N; d['expected'] = K * d.p0
d = d[d.base > 0].sort_index()          # as in spl_regulator_specificity.R: regulators with >= 1 top-50 edge, alphabetical
d['p'] = np.where(d.k >= 1, stats.binom.sf(d.k - 1, K, d.p0), 1.0)
o = np.lexsort((-d.k.values, d.p.values))   # order by p, then by more SPL targets
r = np.empty(len(d), int); r[o] = np.arange(1, len(d) + 1); d['rank_gb'] = r
pp = d.p.values; n = len(pp); s = np.argsort(pp); q = np.empty(n)
q[s] = np.minimum.accumulate((pp[s] * n / np.arange(1, n + 1))[::-1])[::-1]; d['q'] = np.minimum(q, 1)
d['is_SPL'] = d.index.isin(loci)
if os.path.exists(f('VuSPL_as_target_top_regulators.csv')):
    g3 = pd.read_csv(f('VuSPL_as_target_top_regulators.csv'))
    d['k_g3'] = g3.groupby('regulator').size().reindex(d.index).fillna(0).astype(int)
d['itak_family'] = old.drop_duplicates('regulator').set_index('regulator').itak_family.reindex(d.index)
d = d.sort_values('rank_gb').reset_index()
d.to_csv('data/SPL_regulator_specificity_grnboost2.csv', index=False)
print('targets', N, 'VuSPL targets', K, 'regulators', len(d), 'SPL regulators', int(d.is_SPL.sum()))
