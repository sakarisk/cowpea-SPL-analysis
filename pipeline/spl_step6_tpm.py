#!/usr/bin/env python3
"""spl_step6_tpm.py
TPM from the HISAT2 + featureCounts count matrix, using union-of-exons gene lengths from the ann2.FD7K GFF3.
Also: atlas (PRJNA389300) mean TPM per tissue and Tau tissue specificity (log2(TPM+1), 0 = ubiquitous, 1 = one tissue).
usage: python spl_step6_tpm.py COUNTS.csv SAMPLESHEET.csv GFF3 VuSPL_gene_table.csv OUTDIR
"""
import sys, re, gzip, os
import numpy as np, pandas as pd
counts_f, sheet_f, gff_f, cat_f, out = sys.argv[1:6]
os.makedirs(out, exist_ok=True)
norm = lambda s: re.sub(r'^.*\.', '', str(s))          # drop 'vigun.IT97K-499-35.gnm1.ann2.' style prefix
op = gzip.open if gff_f.endswith('.gz') else open
mrna2gene, exons, other, types = {}, {}, {}, {}
with op(gff_f, 'rt') as fh:
    for ln in fh:
        if ln.startswith('#'): continue
        p = ln.rstrip('\n').split('\t')
        if len(p) < 9: continue
        types[p[2]] = types.get(p[2], 0) + 1
        a = dict(kv.split('=', 1) for kv in p[8].split(';') if '=' in kv)
        if p[2] in ('mRNA', 'transcript'): mrna2gene[a['ID']] = a.get('Parent')
        elif p[2] == 'exon' and 'Parent' in a: exons.setdefault(a['Parent'], []).append((int(p[3]), int(p[4])))
        elif p[2] in ('CDS', 'five_prime_UTR', 'three_prime_UTR', 'UTR') and 'Parent' in a: other.setdefault(a['Parent'], []).append((int(p[3]), int(p[4])))
print('GFF feature types:', types)
src = exons if exons else other                              # LIS GFF3 files often have CDS + UTR but no exon rows
print('length source:', 'exon' if exons else 'CDS + UTR', '| transcripts with intervals:', len(src), '| mRNAs:', len(mrna2gene))
ivs = {}
for tx, lst in src.items():
    for tt in tx.split(','):
        g = mrna2gene.get(tt, tt)
        ivs.setdefault(norm(g), []).extend(lst)
print('example gene ids from GFF:', list(ivs)[:3])
def union_len(l):
    l = sorted(l); tot = 0; cs, ce = l[0]
    for s, e in l[1:]:
        if s > ce + 1: tot += ce - cs + 1; cs, ce = s, e
        else: ce = max(ce, e)
    return tot + ce - cs + 1
glen = pd.Series({g: union_len(l) for g, l in ivs.items()}, name='length_bp')
cnt = pd.read_csv(counts_f, index_col=0); cnt.index = [norm(i) for i in cnt.index]
miss = cnt.index.difference(glen.index)
print(f'{len(cnt)} genes in counts, {len(glen)} with exon lengths, {len(miss)} without length (dropped)')
cnt = cnt.loc[cnt.index.intersection(glen.index)]; L = glen.loc[cnt.index]
rpk = cnt.div(L / 1e3, axis=0); tpm = rpk.div(rpk.sum(axis=0) / 1e6, axis=1)
print('column sums of TPM (should be 1e6):', tpm.sum().round(0).unique()[:3])
glen.to_csv(f'{out}/gene_lengths_union_exons.csv')
tpm.round(4).to_csv(f'{out}/tpm_all_genes_all_runs.csv.gz')
cat = pd.read_csv(cat_f); l2v = dict(zip(cat.locus, cat.VuSPL))
v = tpm.loc[[g for g in cat.locus if g in tpm.index]]; v.index = [l2v[g] for g in v.index]
v.round(4).to_csv(f'{out}/VuSPL_TPM_all_runs.csv')
ss = pd.read_csv(sheet_f); a = ss[(ss.study == 'PRJNA389300') & ss.run.isin(tpm.columns)].copy()
a['tissue'] = a.tissue.fillna('unlabelled')
print('atlas tissues (runs):', a.tissue.value_counts().to_dict())
mt = pd.DataFrame({t: tpm[g.run].mean(axis=1) for t, g in a.groupby('tissue')})
mt.round(4).to_csv(f'{out}/atlas_mean_TPM_by_tissue_all_genes.csv.gz')
lab = mt.drop(columns=['unlabelled'], errors='ignore')
x = np.log2(lab + 1); mx = x.max(axis=1)
tau = ((1 - x.div(mx.where(mx > 0), axis=0)).sum(axis=1)) / (lab.shape[1] - 1)
tau[lab.max(axis=1) < 1] = np.nan                           # not expressed (TPM < 1 in every tissue)
res = lab.copy(); res['Tau'] = tau; res['top_tissue'] = lab.idxmax(axis=1)
vs = res.loc[[g for g in cat.locus if g in res.index]]; vs.index = [l2v[g] for g in vs.index]
vs.round(4).to_csv(f'{out}/VuSPL_atlas_TPM_by_tissue_Tau.csv')
print(vs.round(2).to_string())
