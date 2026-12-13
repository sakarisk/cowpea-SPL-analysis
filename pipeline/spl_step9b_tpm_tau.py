#!/usr/bin/env python3
"""spl_step9b_tpm_tau.py: VuSPL TPM and atlas Tau from salmon gene-level TPM.
usage: python spl_step9b_tpm_tau.py GENE_TPM.csv SAMPLESHEET.csv VuSPL_gene_table.csv OUTDIR"""
import sys, re, os
import numpy as np, pandas as pd
tpm_f, sheet_f, cat_f, out = sys.argv[1:5]; os.makedirs(out, exist_ok=True)
norm = lambda s: re.sub(r'^.*\.', '', str(s))
tpm = pd.read_csv(tpm_f, index_col=0); tpm.index = [norm(i) for i in tpm.index]
cat = pd.read_csv(cat_f); l2v = dict(zip(cat.locus, cat.VuSPL))
v = tpm.loc[[g for g in cat.locus if g in tpm.index]]; v.index = [l2v[g] for g in v.index]
v.round(4).to_csv(f'{out}/VuSPL_TPM_all_runs.csv')
print('VuSPL genes found:', len(v), 'of', len(cat), '| missing:', sorted(set(cat.locus) - set(tpm.index)))
ss = pd.read_csv(sheet_f); a = ss[(ss.study == 'PRJNA389300') & ss.run.isin(tpm.columns)].copy()
a['tissue'] = a.tissue.fillna('unlabelled'); print('atlas tissues (runs):', a.tissue.value_counts().to_dict())
mt = pd.DataFrame({t: tpm[g.run].mean(axis=1) for t, g in a.groupby('tissue')})
lab = mt.drop(columns=['unlabelled'], errors='ignore'); x = np.log2(lab + 1); mx = x.max(axis=1)
tau = ((1 - x.div(mx.where(mx > 0), axis=0)).sum(axis=1)) / (lab.shape[1] - 1); tau[lab.max(axis=1) < 1] = np.nan
res = lab.copy(); res['Tau'] = tau; res['top_tissue'] = lab.idxmax(axis=1)
vs = res.loc[[g for g in cat.locus if g in res.index]]; vs.index = [l2v[g] for g in vs.index]
vs.round(4).to_csv(f'{out}/VuSPL_atlas_TPM_by_tissue_Tau.csv'); print(vs.round(2).to_string())
