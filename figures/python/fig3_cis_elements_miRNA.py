"""Fig. 3: promoter cis-element heat map and miR156/157 target sites.
Inputs: fig3a_VuSPL_cis_counts_2kb.csv, fig3a_cis_motif_dictionary.csv, fig3b_VuSPL_miR156_157_sites.csv, Fig2a_clade_membership.csv.
Writes Fig3a_category_totals.csv and Fig3b_VuSPL_15_targets.csv (read by the other figure scripts).
"""
from vuspl_common import *
import pandas as pd, numpy as np, matplotlib.pyplot as plt, collections
from matplotlib.patches import Rectangle
cis=pd.read_csv(inp('fig3a_VuSPL_cis_counts_2kb.csv')).set_index('VuSPL')
dic=pd.read_csv(inp('fig3a_cis_motif_dictionary.csv'))
sites=pd.read_csv(inp('fig3b_VuSPL_miR156_157_sites.csv'))
g5=sites[sites.miRNA.str.endswith('-5p')]
fam=g5.groupby('VuSPL').family.apply(lambda s:'both' if s.nunique()==2 else s.iloc[0]); print(fam.value_counts().to_dict(), fam[fam!='both'].to_dict())
cats=dic.set_index('element').category
cc={c:[e for e in dic.element if cats[e]==c] for c in ['light','hormone','stress','development']}
tot=pd.DataFrame({c:cis[v].sum(axis=1) for c,v in cc.items()})

import matplotlib.colors as mcolors
mem=pd.read_csv('Fig2a_clade_membership.csv'); mem=mem[mem.VuSPL.notna()].sort_values('tree_order')
order=list(mem.VuSPL); clade=dict(zip(mem.VuSPL,mem.clade))
CLC=dict(zip(['SPL7','SPL13','SPL6','SPL8','SPL9/15','SPL2/10/11','SPL3/4/5','SPL1/12/14/16'],['#4E79A7','#F28E2B','#59A14F','#B07AA1','#EDC948','#76B7B2','#E15759','#9C755F']))
CATC={'light':'#E6B800','hormone':'#7B3294','stress':'#D55E00','development':'#009E73'}
W,H=7.2,8.3
fig=plt.figure(figsize=(W,H))
elems=list(dic.element); ne=len(elems); nr=len(order)
a_t=1.0; row=0.118
mat=cis.loc[order,elems].values
cap=8
norm=mcolors.PowerNorm(0.6,vmin=0,vmax=cap)
d=g5.sort_values('expectation').groupby('VuSPL').first()
tg=[g for g in order if g in d.index]; print(len(tg),'targets')
novel={'VuSPL8','VuSPL16','VuSPL17','VuSPL19','VuSPL26'}

apply_figure_style(sizes=(9,8,7))
W,H=7.2,8.3
fig=plt.figure(figsize=(W,H))
def axin(l,t,w,h): return fig.add_axes([l/W,(H-t-h)/H,w/W,h/H])
a_t=1.0; row=0.118
axh=axin(1.0,a_t,4.0,nr*row); axb=axin(5.15,a_t,1.9,nr*row)
axh.imshow(np.minimum(mat,cap),cmap='Blues',norm=norm,aspect='auto',extent=(0,ne,nr,0),interpolation='nearest')
for i in range(nr):
    for j in range(ne):
        v=mat[i,j]
        if v>0: axh.text(j+0.5,i+0.5,str(v),ha='center',va='center',fontsize=7,color='white' if min(v,cap)>=5 else 'black')
x=0
for c,v in cc.items():
    axh.add_patch(Rectangle((x,-1.2),len(v),0.9,color=CATC[c],lw=0,clip_on=False))
    axh.text(x+len(v)/2,-1.7,c if len(v)>3 else 'dev.',ha='center',va='bottom',fontsize=7,clip_on=False)
    if x>0: axh.axvline(x,color='white',lw=1.5)
    x+=len(v)
axh.set_xticks(np.arange(ne)+0.5); axh.set_xticklabels(elems,rotation=90,fontsize=7,va='top'); axh.tick_params(length=0,pad=1)
axh.set_yticks(np.arange(nr)+0.5); axh.set_yticklabels(order,fontsize=7); axh.tick_params(axis='y',length=0,pad=2)
axh.set_xlim(0,ne); axh.set_ylim(nr,0)
for s in axh.spines.values(): s.set_visible(False)
axc=axin(0.4,a_t,0.1,nr*row); axc.set_xlim(0,1); axc.set_ylim(nr,0); axc.axis('off')
for i,g in enumerate(order): axc.add_patch(Rectangle((0,i),1,1,color=CLC[clade[g]],lw=0))
left=np.zeros(nr)
for c in cc:
    v=tot.loc[order,c].values; axb.barh(np.arange(nr)+0.5,v,left=left,color=CATC[c],height=0.8,lw=0); left+=v
axb.set_ylim(nr,0); axb.set_yticks([]); axb.set_xlim(0,left.max()*1.03)
for s in ('left','top','right'): axb.spines[s].set_visible(False)
axb.set_xlabel('Elements per promoter',fontsize=7,labelpad=2); axb.tick_params(axis='x',labelsize=7,length=2,pad=1)
ky=a_t+nr*row+0.95
cax=axin(1.0,ky,1.2,0.09); cax.imshow(np.linspace(0,1,100)[None,:],cmap='Blues',aspect='auto'); cax.set_xticks([]); cax.set_yticks([])
cax.text(-0.04,0.5,'0',transform=cax.transAxes,ha='right',va='center',fontsize=7); cax.text(1.04,0.5,f'≥{cap} per promoter',transform=cax.transAxes,ha='left',va='center',fontsize=7)
for s in cax.spines.values(): s.set_visible(False)
panel_letter(axc,'a',dx=-1.5,dy=1.12)
b_t=ky+0.45
cw=0.062; bh=0.37; nrow=8
axa=axin(0.4,b_t,6.7,nrow*bh+0.2); axa.set_xlim(0,6.7); axa.set_ylim(nrow*bh+0.2,0); axa.axis('off')
mono='DejaVu Sans Mono'
for k,g in enumerate(tg):
    r=d.loc[g]; col=k//nrow; i=k%nrow; x0=col*3.4; y0=0.18+i*bh
    tgt=r.target_3to5_aligned[::-1]; mir=r.miRNA_5to3[::-1]; pr=r.pairing[::-1]; n=len(mir)
    xs=x0+0.85+(22-n)*cw
    axa.add_patch(Rectangle((xs+(n-13)*cw,y0-0.015),12*cw,0.265,color='#EEEEEE',lw=0,zorder=0))
    for j in range(n):
        cx=xs+(j+0.5)*cw; bad=pr[j]==' '
        axa.text(cx,y0+0.045,tgt[j],ha='center',va='center',fontsize=7,family=mono,color='#C0392B' if bad else 'k')
        axa.text(cx,y0+0.215,mir[j],ha='center',va='center',fontsize=7,family=mono,color='#C0392B' if bad else 'k')
        if pr[j]=='|': axa.plot([cx,cx],[y0+0.1,y0+0.16],color='#555555',lw=0.5)
        elif pr[j]==':': axa.plot([cx,cx],[y0+0.12,y0+0.14],color='#E69F00',lw=1.2)
    axa.text(xs-0.03,y0+0.045,'5′',ha='right',va='center',fontsize=7); axa.text(xs+n*cw+0.03,y0+0.045,'3′',ha='left',va='center',fontsize=7)
    axa.text(xs-0.03,y0+0.215,'3′',ha='right',va='center',fontsize=7); axa.text(xs+n*cw+0.03,y0+0.215,'5′',ha='left',va='center',fontsize=7)
    axa.text(x0,y0+0.04,g,fontsize=7,fontweight='bold',va='center',color='#D55E00' if g in novel else 'k')
    axa.text(x0,y0+0.16,'3′UTR' if r.region=='3UTR' else r.region,fontsize=7,va='center',color='#555555')
    axa.text(x0+2.5,y0+0.045,r.miRNA.replace('-5p',''),fontsize=7,va='center')
    axa.text(x0+2.5,y0+0.215,f'E = {r.expectation:g}',fontsize=7,va='center',color='#555555')
panel_letter(axa,'b',dx=-0.0,dy=1.0)
ky2=b_t+nrow*bh+0.35
kax=axin(0.4,ky2,6.7,0.16); kax.axis('off'); kax.set_xlim(0,6.7); kax.set_ylim(0,1)
kax.text(0.0,0.5,'VuSPL',fontsize=7,fontweight='bold',color='#D55E00',va='center'); kax.text(0.42,0.5,'absent from PmiREN',fontsize=7,va='center')
kax.add_patch(Rectangle((1.9,0.15),0.2,0.7,color='#EEEEEE',lw=0)); kax.text(2.15,0.5,'seed (miRNA nt 2-13)',fontsize=7,va='center')
kax.plot([3.85,3.85],[0.3,0.7],color='#555555',lw=0.5); kax.text(3.92,0.5,'Watson-Crick',fontsize=7,va='center')
kax.plot([4.95,4.95],[0.4,0.6],color='#E69F00',lw=1.2); kax.text(5.02,0.5,'G:U',fontsize=7,va='center')
kax.text(5.45,0.5,'mismatch',fontsize=7,color='#C0392B',va='center')
# Methods:
# 1. Promoters: 2,000 bp upstream of the transcript start of each VuSPL primary transcript (ann2.FD7K); both strands scanned with a 28-motif consensus dictionary (not PlantCARE), exact/IUPAC matches, so ABRE (ACGTG) overlaps the G-box (CACGTG).
# 2. Panel a: heat map shows counts per motif (colour capped at 8), rows follow the Fig. 2 tree order; bars sum motifs within each functional category.
# 3. miRNA: guide-strand (-5p) miR156/miR157 sequences scanned against every spliced transcript of each VuSPL locus; ungapped psRNATarget-like score (mismatch 1, G:U 0.5, doubled in the seed), best site with E <= 5; the lowest-E site is drawn for each gene.
# 4. Rows in panel b follow the Fig. 2 tree order; the five VuSPLs marked as absent from PmiREN come from the earlier project cross-check against PmiREN cowpea predictions, which this run did not repeat.
fig.savefig('Fig3_VuSPL_cis_miRNA.png',dpi=400,bbox_inches='tight')
chk=render_check(fig,bbox_inches='tight',final_width_in=7.2,min_pt=7); print(chk)
plt.close(fig)
from PIL import Image; im=Image.open('Fig3_VuSPL_cis_miRNA.png'); print(im.size[0]/400,im.size[1]/400)

from_67_done=True

t=g5.sort_values('expectation').groupby('VuSPL').first().reset_index()
t['in_PmiREN_earlier_check']=t.VuSPL.map(lambda g:'absent' if g in novel else 'present')
t=t.set_index('VuSPL').loc[tg].reset_index()
t[['VuSPL','locus','family','miRNA','expectation','region','in_PmiREN_earlier_check']].merge(fam.rename('families_hit').reset_index(),on='VuSPL').to_csv('Fig3b_VuSPL_15_targets.csv',index=False)
tot.loc[order].to_csv('Fig3a_category_totals.csv')

