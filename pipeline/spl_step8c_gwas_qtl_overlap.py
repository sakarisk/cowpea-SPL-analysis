#!/usr/bin/env python3
"""Overlap VuSPL genes with GWAS SNPs (within --win bp) and QTL intervals. Column names auto-detected; prints what it found."""
import argparse, re, glob
import pandas as pd, numpy as np
ap=argparse.ArgumentParser()
ap.add_argument('--gene_table'); ap.add_argument('--gwas',nargs='*',default=[]); ap.add_argument('--qtl',nargs='*',default=[])
ap.add_argument('--out'); ap.add_argument('--win',type=int,default=100000); ap.add_argument('--p',type=float,default=1e-5)
a=ap.parse_args()
def chrn(x):
    m=re.findall(r'\d+',str(x)); return int(m[-1]) if m else None
def pick(df,names):
    low={c.lower():c for c in df.columns}
    for n in names:
        if n in low: return low[n]
def rd(f):
    sep=',' if f.endswith('.csv') else None
    return pd.read_csv(f,sep=sep,engine='python')
cat=pd.read_csv(a.gene_table); cat['c']=cat.chrom.map(chrn)
G=[];Qt=[]
for pat in a.gwas:
    for f in glob.glob(pat):
        d=rd(f); cc=pick(d,['chr','chrom','chromosome','#chrom']); pc=pick(d,['pos','bp','position','ps','base_pair_location']); vc=pick(d,['p','pval','p_value','p.value','p_wald','pvalue','p_lrt'])
        tc=pick(d,['trait','phenotype','pheno','environment'])
        print('GWAS',f,'rows',len(d),'chr',cc,'pos',pc,'p',vc,'trait',tc,'| columns:',list(d.columns)[:12])
        if not(cc and pc and vc): print('  !! cannot detect chr/pos/p, skipped'); continue
        x=pd.DataFrame({'c':d[cc].map(chrn),'pos':pd.to_numeric(d[pc],errors='coerce'),'p':pd.to_numeric(d[vc],errors='coerce'),'trait':d[tc] if tc else f.split('/')[-1],'source':f.split('/')[-1]})
        if 'snp' in [c.lower() for c in d.columns]: x['snp']=d[pick(d,['snp'])]
        G.append(x[x.p<=a.p])
for pat in a.qtl:
    for f in glob.glob(pat):
        d=rd(f); cc=pick(d,['chr','chrom','chromosome','#chrom']); sc=pick(d,['start','left','from','qtl_start']); ec=pick(d,['end','right','to','qtl_end']); tc=pick(d,['trait','name','qtl','phenotype'])
        print('QTL',f,'rows',len(d),'chr',cc,'start',sc,'end',ec,'trait',tc,'| columns:',list(d.columns)[:12])
        if not(cc and sc and ec): print('  !! cannot detect chr/start/end, skipped'); continue
        Qt.append(pd.DataFrame({'c':d[cc].map(chrn),'start':pd.to_numeric(d[sc],errors='coerce'),'end':pd.to_numeric(d[ec],errors='coerce'),'trait':d[tc] if tc else f.split('/')[-1],'source':f.split('/')[-1]}))
G=pd.concat(G) if G else pd.DataFrame(columns=['c','pos','p','trait','source'])
Qt=pd.concat(Qt) if Qt else pd.DataFrame(columns=['c','start','end','trait','source'])
print('significant SNPs kept (p<=%g):'%a.p,len(G),'| QTL intervals:',len(Qt))
rg=[];rq=[]
for r in cat.itertuples():
    s=G[(G.c==r.c)&(G.pos>=r.start-a.win)&(G.pos<=r.end+a.win)].copy()
    s['VuSPL']=r.VuSPL; s['locus']=r.locus; s['in_gene']=(s.pos>=r.start)&(s.pos<=r.end)
    s['dist_bp']=np.where(s.pos<r.start,r.start-s.pos,np.where(s.pos>r.end,s.pos-r.end,0)); rg.append(s)
    q=Qt[(Qt.c==r.c)&(Qt.start<=r.end)&(Qt.end>=r.start)].copy(); q['VuSPL']=r.VuSPL; q['locus']=r.locus; rq.append(q)
RG=pd.concat(rg); RQ=pd.concat(rq)
RG.to_csv(a.out+'_GWAS_overlap.csv',index=False); RQ.to_csv(a.out+'_QTL_overlap.csv',index=False)
S=cat[['VuSPL','locus','chrom','start','end']].copy()
S['n_gwas_snps']=S.VuSPL.map(RG.groupby('VuSPL').size()).fillna(0).astype(int)
S['min_p']=S.VuSPL.map(RG.groupby('VuSPL').p.min())
S['gwas_traits']=S.VuSPL.map(RG.groupby('VuSPL').trait.agg(lambda t:';'.join(sorted(set(map(str,t))))))
S['n_qtl']=S.VuSPL.map(RQ.groupby('VuSPL').size()).fillna(0).astype(int)
S['qtl_traits']=S.VuSPL.map(RQ.groupby('VuSPL').trait.agg(lambda t:';'.join(sorted(set(map(str,t))))))
S.to_csv(a.out+'_GWAS_QTL_summary.csv',index=False); print(S.to_string())
