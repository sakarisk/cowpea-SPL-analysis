#!/usr/bin/env python3
"""Computational validation of the VuSPL regulator-specificity result.

  python3 vuspl_grn_validation.py null    GRN_DIR GENE_TABLE.csv OUT_DIR [--nperm 10000] [--counts COUNTS.csv] [--seed 1]
  python3 vuspl_grn_validation.py compare GRN_DIR_A GRN_DIR_B GENE_TABLE.csv OUT_DIR

GRN_DIR holds grnboost2_edges.tsv.gz (columns regulator, target, importance) and regulators.txt.
GENE_TABLE.csv has a 'locus' column (the 26 VuSPL gene IDs).

null:    permutation test of "SPL transcription factors rank high among regulators of VuSPL genes".
         Each permutation draws K random target genes, recomputes every regulator's binomial p and rank
         exactly as in build_specificity.py, and records how many SPL TFs reach rank <= 40 and <= 100, plus the
         median SPL rank. Null A: uniform random targets. Null B (with --counts): targets matched one-to-one to the
         VuSPL targets on mean log2(count + 1) decile.
compare: rebuilds the specificity table for two edge sets (e.g. 75 runs vs all 146 runs) and reports rank
         correlation, overlap of the top 40 and top 100 regulators, and the SPL TF ranks in both.
"""
import sys, os, argparse, numpy as np, pandas as pd
from scipy import stats, sparse

def load(grn_dir, gene_table):
    e = pd.read_csv(os.path.join(grn_dir, 'grnboost2_edges.tsv.gz'), sep='\t')
    regs = [l.strip() for l in open(os.path.join(grn_dir, 'regulators.txt')) if l.strip()]
    loci = set(pd.read_csv(gene_table).locus)
    top = e.sort_values(['target', 'importance'], ascending=[True, False]).groupby('target').head(50)
    return top, regs, loci

def matrix(top, regs):
    tg = pd.Index(sorted(top.target.unique())); rg = pd.Index(regs)
    ti = tg.get_indexer(top.target); ri = rg.get_indexer(top.regulator)
    ok = ri >= 0
    M = sparse.csr_matrix((np.ones(ok.sum(), dtype=np.int32), (ti[ok], ri[ok])), shape=(len(tg), len(rg)))
    return M, tg, rg

def rank_from_k(k, p0, K):
    p = np.where(k >= 1, stats.binom.sf(k - 1, K, p0), 1.0)
    o = np.lexsort((-k, p)); r = np.empty(len(k), int); r[o] = np.arange(1, len(k) + 1)
    return p, r

def observed(M, tg, rg, loci):
    N = M.shape[0]; base = np.asarray(M.sum(0)).ravel(); keep = base > 0
    vt = np.where(tg.isin(loci))[0]; K = len(vt)
    k = np.asarray(M[vt].sum(0)).ravel().astype(float)
    p0 = base / N
    p, r = rank_from_k(k[keep], p0[keep], K)
    return keep, p0, K, vt, p, r

def null_cmd(a):
    top, regs, loci = load(a.grn_dir, a.gene_table)
    M, tg, rg = matrix(top, regs)
    keep, p0, K, vt, p, r = observed(M, tg, rg, loci)
    names = rg[keep]; spl = np.where(names.isin(loci))[0]
    obs = dict(top40=int((r[spl] <= 40).sum()), top100=int((r[spl] <= 100).sum()), median_rank=float(np.median(r[spl])))
    print('targets', M.shape[0], 'K', K, 'SPL TFs', len(spl), 'observed', obs)
    rng = np.random.default_rng(a.seed); N = M.shape[0]
    pool = np.setdiff1d(np.arange(N), vt)
    strata = None
    if a.counts:
        c = pd.read_csv(a.counts, index_col=0)
        m = np.log2(c.reindex(tg).mean(axis=1).fillna(0).values + 1)
        dec = pd.qcut(pd.Series(m).rank(method='first'), 10, labels=False).values
        strata = {d: pool[dec[pool] == d] for d in range(10)}
        vdec = dec[vt]
    res = {'uniform': [], 'matched': []}
    for i in range(a.nperm):
        for kind in ('uniform', 'matched'):
            if kind == 'matched' and strata is None: continue
            idx = rng.choice(pool, K, replace=False) if kind == 'uniform' else np.array([rng.choice(strata[d]) for d in vdec])
            kk = np.asarray(M[idx].sum(0)).ravel().astype(float)
            pp, rr = rank_from_k(kk[keep], p0[keep], K)
            res[kind].append((int((rr[spl] <= 40).sum()), int((rr[spl] <= 100).sum()), float(np.median(rr[spl]))))
    os.makedirs(a.out_dir, exist_ok=True); rows = []
    for kind, v in res.items():
        if not v: continue
        v = np.array(v); 
        for j, nm in enumerate(['top40', 'top100', 'median_rank']):
            o = obs[nm]
            more = (v[:, j] >= o) if nm != 'median_rank' else (v[:, j] <= o)
            rows.append(dict(null=kind, statistic=nm, observed=o, null_mean=v[:, j].mean(), null_p95=np.percentile(v[:, j], 95 if nm != 'median_rank' else 5),
                             empirical_p=(1 + more.sum()) / (1 + len(v)), nperm=len(v)))
        np.save(os.path.join(a.out_dir, f'null_{kind}.npy'), v)
    out = pd.DataFrame(rows); out.to_csv(os.path.join(a.out_dir, 'grn_permutation_null_summary.csv'), index=False); print(out.to_string())

def table(grn_dir, gene_table):
    top, regs, loci = load(grn_dir, gene_table)
    M, tg, rg = matrix(top, regs); keep, p0, K, vt, p, r = observed(M, tg, rg, loci)
    return pd.DataFrame({'regulator': rg[keep], 'p': p, 'rank': r, 'is_SPL': rg[keep].isin(loci)}).set_index('regulator'), len(tg), K

def compare_cmd(a):
    A, nA, KA = table(a.dir_a, a.gene_table); B, nB, KB = table(a.dir_b, a.gene_table)
    j = A.join(B, lsuffix='_A', rsuffix='_B', how='inner')
    rho = stats.spearmanr(j.rank_A, j.rank_B)
    lines = [f'A: {nA} targets, {KA} VuSPL targets; B: {nB} targets, {KB} VuSPL targets; shared regulators {len(j)}',
             f'Spearman rho of regulator ranks: {rho.correlation:.3f} (p={rho.pvalue:.2g})']
    for n in (40, 100):
        ta = set(A.index[A['rank'] <= n]); tb = set(B.index[B['rank'] <= n])
        lines.append(f'top {n}: overlap {len(ta & tb)} of {n}; SPL TFs in top {n}: A={int(A[A.is_SPL]["rank"].le(n).sum())}, B={int(B[B.is_SPL]["rank"].le(n).sum())}')
    os.makedirs(a.out_dir, exist_ok=True)
    j[j.is_SPL_A].sort_values('rank_A').to_csv(os.path.join(a.out_dir, 'spl_tf_ranks_A_vs_B.csv'))
    j.to_csv(os.path.join(a.out_dir, 'all_regulator_ranks_A_vs_B.csv'))
    open(os.path.join(a.out_dir, 'grn_compare_summary.txt'), 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest='cmd', required=True)
    n = sp.add_parser('null'); n.add_argument('grn_dir'); n.add_argument('gene_table'); n.add_argument('out_dir')
    n.add_argument('--nperm', type=int, default=10000); n.add_argument('--counts'); n.add_argument('--seed', type=int, default=1)
    c = sp.add_parser('compare'); c.add_argument('dir_a'); c.add_argument('dir_b'); c.add_argument('gene_table'); c.add_argument('out_dir')
    a = ap.parse_args(); null_cmd(a) if a.cmd == 'null' else compare_cmd(a)
