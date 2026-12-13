#!/usr/bin/env python3
"""Permutation test for GWAS/QTL overlap of the VuSPL genes.

  python3 gwas_permutation.py LOCI.csv GFF3(.gz) GENE_TABLE.csv OUT_DIR [--flank 250000] [--wide 1000000] [--nperm 10000] [--seed 1]

LOCI.csv: one row per GWAS/QTL locus with chromosome and start (and end, if an interval). Column names are detected
(chrom|chr|chromosome|scaffold, start|pos|position|bp_start, end|stop|bp_end). Rows without usable coordinates are dropped.
Observed: number of VuSPL genes with >= 1 locus within FLANK of the gene body, and within WIDE.
Null: the same statistic for 26 random protein-coding genes drawn on the same chromosomes as the VuSPL genes
(so chromosome-level locus density is controlled). Reports empirical one-sided p = (1 + #null >= observed) / (1 + nperm).
"""
import sys, os, gzip, re, argparse, numpy as np, pandas as pd

def col(df, names):
    low = {c.lower().strip(): c for c in df.columns}
    for n in names:
        if n in low: return low[n]
    raise SystemExit(f'none of {names} found in columns: {list(df.columns)}')

def genes_from_gff(path):
    op = gzip.open if path.endswith('.gz') else open; rows = []
    for l in op(path, 'rt'):
        if l.startswith('#'): continue
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'gene': continue
        m = re.search(r'ID=([^;]+)', f[8])
        if m: rows.append((m.group(1), f[0], int(f[3]), int(f[4])))
    g = pd.DataFrame(rows, columns=['gene', 'chrom', 'start', 'end'])
    g['chrom'] = g.chrom.str.replace(r'^.*(Vu\d\d)$', r'\1', regex=True)
    return g

def norm_chrom(x):
    s = str(x); m = re.search(r'(\d+)$', s)
    return f'Vu{int(m.group(1)):02d}' if m else s

def count_near(genes, loci, flank):
    out = np.zeros(len(genes), int)
    for ch, idx in genes.groupby('chrom').indices.items():
        L = loci[loci.chrom == ch]
        if L.empty: continue
        gs = genes.start.values[idx][:, None]; ge = genes.end.values[idx][:, None]
        near = (L.start.values[None, :] <= ge + flank) & (L.end.values[None, :] >= gs - flank)
        out[idx] = near.sum(1)
    return out

def main():
    ap = argparse.ArgumentParser()
    for a in ('loci', 'gff', 'gene_table', 'out_dir'): ap.add_argument(a)
    ap.add_argument('--flank', type=int, default=250000); ap.add_argument('--wide', type=int, default=1000000)
    ap.add_argument('--nperm', type=int, default=10000); ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    L = pd.read_csv(a.loci); cc, sc = col(L, ['chrom', 'chr', 'chromosome', 'scaffold']), col(L, ['start', 'pos', 'position', 'bp_start', 'start_bp'])
    try: ec = col(L, ['end', 'stop', 'bp_end', 'end_bp'])
    except SystemExit: ec = None
    loci = pd.DataFrame({'chrom': L[cc].map(norm_chrom), 'start': pd.to_numeric(L[sc], errors='coerce')})
    loci['end'] = pd.to_numeric(L[ec], errors='coerce') if ec else loci.start
    loci['end'] = loci.end.fillna(loci.start); loci = loci.dropna(subset=['start']); loci = loci[loci.chrom.str.startswith('Vu')]
    G = genes_from_gff(a.gff); cat = pd.read_csv(a.gene_table)
    G['gene_base'] = G.gene.str.replace(r'^.*\.(Vigun\w+)$', r'\1', regex=True)
    V = G[G.gene_base.isin(set(cat.locus))].reset_index(drop=True)
    print(f'loci with coordinates: {len(loci)}; genes: {len(G)}; VuSPL genes found in GFF: {len(V)} of {len(cat)}')
    if len(V) < len(cat): print('WARNING: some gene-table loci not found in the GFF gene IDs')
    rng = np.random.default_rng(a.seed); pool = {ch: G[(G.chrom == ch) & ~G.gene_base.isin(set(cat.locus))].reset_index(drop=True) for ch in V.chrom.unique()}
    rows = []
    for name, fl in (('within_flank', a.flank), ('within_wide', a.wide)):
        obs_n = count_near(V, loci, fl); obs = int((obs_n > 0).sum()); obs_mean = float(obs_n.mean())
        null = np.empty((a.nperm, 2))
        for i in range(a.nperm):
            pick = pd.concat([pool[ch].iloc[rng.integers(0, len(pool[ch]), n)] for ch, n in V.chrom.value_counts().items()])
            c = count_near(pick.reset_index(drop=True), loci, fl); null[i] = ((c > 0).sum(), c.mean())
        for j, st in enumerate(['genes_with_locus', 'mean_loci_per_gene']):
            o = obs if j == 0 else obs_mean
            rows.append(dict(window=name, bp=fl, statistic=st, observed=o, null_mean=null[:, j].mean(), null_p95=np.percentile(null[:, j], 95),
                             empirical_p=(1 + (null[:, j] >= o).sum()) / (1 + a.nperm), nperm=a.nperm))
        V[name + '_n_loci'] = obs_n
    os.makedirs(a.out_dir, exist_ok=True)
    out = pd.DataFrame(rows); out.to_csv(os.path.join(a.out_dir, 'gwas_permutation_summary.csv'), index=False)
    V[['gene', 'chrom', 'start', 'end', 'within_flank_n_loci', 'within_wide_n_loci']].to_csv(os.path.join(a.out_dir, 'vuspl_locus_counts.csv'), index=False)
    print(out.to_string())
main()
