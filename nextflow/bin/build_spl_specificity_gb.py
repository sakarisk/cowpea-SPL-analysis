#!/usr/bin/env python3
"""Per-regulator specificity table for a GRNBoost2 network, in the format of SPL_regulator_specificity_grnboost2.csv.
Uses the same load/matrix/observed/rank functions as vuspl_grn_validation.py (top 50 regulators per target,
binomial p of VuSPL targets per regulator, rank by p then k). q is Benjamini-Hochberg over all regulators.
  python bin/build_spl_specificity_gb.py GRN_DIR GENE_TABLE.csv TF_LIST.txt OUT.csv [--check OLD_TABLE.csv]
Run from the project folder with PYTHONPATH set to it."""
import sys, os, argparse, numpy as np, pandas as pd
import vuspl_grn_validation as V
ap = argparse.ArgumentParser()
ap.add_argument('grn_dir'); ap.add_argument('gene_table'); ap.add_argument('tf_list'); ap.add_argument('out_csv')
ap.add_argument('--check'); a = ap.parse_args()
top, regs, loci = V.load(a.grn_dir, a.gene_table)
M, tg, rg = V.matrix(top, regs)
keep, p0, K, vt, p, r = V.observed(M, tg, rg, loci)
N = M.shape[0]
base = np.asarray(M.sum(0)).ravel()
k = np.asarray(M[vt].sum(0)).ravel().astype(float)
names = rg[keep]
n = len(p); o = np.argsort(p, kind='mergesort'); ps = p[o]
qs = np.minimum.accumulate((ps * n / np.arange(1, n + 1))[::-1])[::-1]
q = np.empty(n); q[o] = np.minimum(qs, 1.0)
fam = pd.read_csv(a.tf_list, sep='\t', header=None, comment='#', dtype=str)
fam = dict(zip(fam[0], fam[1]))
out = pd.DataFrame({'regulator': names, 'base': base[keep].astype(int), 'k': k[keep].astype(int),
    'p0': p0[keep], 'expected': K * p0[keep], 'p': p, 'q': q, 'rank_gb': r,
    'is_SPL': names.isin(loci), 'itak_family': [fam.get(x, '') for x in names]}).sort_values('rank_gb')
os.makedirs(os.path.dirname(os.path.abspath(a.out_csv)), exist_ok=True)
out.to_csv(a.out_csv, index=False)
s = out[out.is_SPL]
print(f'targets N={N}; VuSPL targets K={K}; regulators kept={len(out)}; SPL TFs={len(s)}')
print('SPL TFs in top 40 / top 100:', int((s.rank_gb <= 40).sum()), '/', int((s.rank_gb <= 100).sum()),
      '; expected in top 40 by chance:', round(len(s) * 40 / len(out), 2))
print('regulators with q<0.05:', int((out.q < 0.05).sum()), '; smallest SPL q:', float(s.q.min()))
if a.check:
    old = pd.read_csv(a.check).set_index('regulator'); new = out.set_index('regulator')
    j = old.join(new, lsuffix='_old', rsuffix='_new', how='outer'); b = j.dropna(subset=['p_old', 'p_new'])
    print('CHECK against', a.check, ': old', len(old), 'new', len(new), 'shared', len(b))
    print('  max |p diff|', float((b.p_old - b.p_new).abs().max()), '; rank_gb equal', int((b.rank_gb_old == b.rank_gb_new).sum()),
          'of', len(b), '; k equal', int((b.k_old == b.k_new).sum()), '; base equal', int((b.base_old == b.base_new).sum()),
          '; max |q diff|', float((b.q_old - b.q_new).abs().max()))
