#!/usr/bin/env python3
"""Transfer Arabidopsis STRING interactions to cowpea via best-hit orthology (diamond/blastp outfmt6 file)."""
import sys, gzip, re, argparse
import pandas as pd
ap=argparse.ArgumentParser()
ap.add_argument('--hits'); ap.add_argument('--links'); ap.add_argument('--gene_table'); ap.add_argument('--out')
ap.add_argument('--minscore',type=int,default=700); ap.add_argument('--evalue',type=float,default=1e-10); ap.add_argument('--qcov',type=float,default=50)
a=ap.parse_args()
def gene(i):
    i=i.split()[0]; i=re.sub(r'^.*ann2\.','',i); return re.sub(r'\.\d+$','',i)
h=pd.read_csv(a.hits,sep='\t',header=None,names=['q','s','pident','len','evalue','bitscore','qcovs'])
h=h[(h.evalue<=a.evalue)&(h.qcovs>=a.qcov)].copy(); h['gene']=h.q.map(gene)
best=h.sort_values('bitscore',ascending=False).drop_duplicates('gene')
g2a=dict(zip(best.gene,best.s)); print('cowpea genes with an Arabidopsis best hit:',len(g2a))
a2g={}
for g,s in g2a.items(): a2g.setdefault(s,[]).append(g)
cat=pd.read_csv(a.gene_table); vus=dict(zip(cat.locus,cat.VuSPL))
orth=pd.DataFrame([{'VuSPL':vus[l],'locus':l,'at_protein':g2a.get(l),**({'pident':best.set_index('gene').loc[l,'pident'],'evalue':best.set_index('gene').loc[l,'evalue']} if l in g2a else {})} for l in cat.locus])
orth.to_csv(a.out+'_VuSPL_orthologs.csv',index=False); print(orth.to_string())
L=pd.read_csv(a.links,sep=' ')
L=L[(L.combined_score>=a.minscore)&((L.experimental>0)|(L.database>0))]
L=L[L.protein1.isin(a2g)&L.protein2.isin(a2g)]
print('transferable STRING edges after filters:',len(L))
seeds=set(orth.at_protein.dropna())
first=L[L.protein1.isin(seeds)|L.protein2.isin(seeds)]
nb=set(first.protein1)|set(first.protein2)
sub=L[L.protein1.isin(nb)&L.protein2.isin(nb)]
rows=[]
for r in sub.itertuples():
    for g1 in a2g[r.protein1]:
        for g2 in a2g[r.protein2]:
            if g1<g2:
                rows.append(dict(gene1=g1,gene2=g2,at1=r.protein1,at2=r.protein2,combined=r.combined_score,experimental=r.experimental,database=r.database,
                                 first_shell=(r.protein1 in seeds or r.protein2 in seeds)))
if not rows: sys.exit('no transferable edges found; check orthologs file and filters')
E=pd.DataFrame(rows).drop_duplicates(['gene1','gene2']).copy()
E['gene1_VuSPL']=E.gene1.map(vus); E['gene2_VuSPL']=E.gene2.map(vus)
E.to_csv(a.out+'_edges.csv',index=False)
deg=pd.concat([E[E.first_shell].gene1.map(vus),E[E.first_shell].gene2.map(vus)]).dropna().value_counts()
print('VuSPL first-shell partner counts:\n',deg.to_string())
pn=pd.read_csv(a.links.replace('links.detailed','info').replace('.txt.gz','.txt.gz'),sep='\t') if False else None
print('edges written',len(E))
