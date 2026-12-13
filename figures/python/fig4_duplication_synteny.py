"""Fig. 4: paralog arcs, Ka/Ks, cross-species synteny.
Inputs: VuSPL_gene_table.csv, project_VuSPL_chrom_sizes.tsv, VuSPL_cross_species_synteny.csv, VuSPL_kaks.csv, Fig2a_clade_membership.csv.
"""
from vuspl_common import *
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
apply_figure_style(sizes=(9,8,7))
vc=pd.read_csv(inp('VuSPL_gene_table.csv'))
mem=pd.read_csv('Fig2a_clade_membership.csv'); mem=mem[mem.VuSPL.notna()]
clade=dict(zip(mem.VuSPL,mem.clade))
cs=pd.read_csv(inp('VuSPL_cross_species_synteny.csv'))
kk=pd.read_csv(inp('VuSPL_kaks.csv'))
chs=pd.read_csv(inp('project_VuSPL_chrom_sizes.tsv'),sep='\t',header=None,names=['chrom','size']).set_index('chrom')['size']/1e6
ORDER=['SPL7','SPL13','SPL6','SPL8','SPL9/15','SPL2/10/11','SPL3/4/5','SPL1/12/14/16']
CLC=dict(zip(ORDER,['#4E79A7','#F28E2B','#59A14F','#B07AA1','#EDC948','#76B7B2','#E15759','#9C755F']))
l2v=dict(zip(vc.locus,vc.VuSPL)); vc['mid']=(vc.start+vc.end)/2e6
kk['v1']=kk.gene1.map(l2v); kk['v2']=kk.gene2.map(l2v)
kk['c1']=kk.v1.map(clade); kk['c2']=kk.v2.map(clade)
kk['sat']=kk.Ks>2
kk['lab']=kk.v1+'–'+kk.v2
print(kk[['lab','c1','c2','Ks','Ka_Ks','sat']].to_string())
# ortholog counts
cnt=cs.groupby(['VuSPL','species']).ortholog.nunique().unstack(fill_value=0).reindex(vc.VuSPL).fillna(0).astype(int)
cnt['clade']=cnt.index.map(clade); cnt['n']=[int(v[5:]) for v in cnt.index]
cnt['ci']=cnt.clade.map({c:i for i,c in enumerate(ORDER)})
cnt=cnt.sort_values(['ci','n'])
print(cnt.to_string()); print((cnt[['glyma','vigra']]>0).sum().to_dict())
# genome layout
GAP=6; off={}; x=0
for c,s in chs.items(): off[c]=x; x+=s+GAP
tot=x-GAP
vc['x']=vc.chrom.map(off)+vc.mid; vx=dict(zip(vc.VuSPL,vc.x))
kk=kk.sort_values('Ks').reset_index(drop=True); yy=np.arange(len(kk))

apply_figure_style(sizes=(9,8,7))
W,H=7.2,6.9
fig=plt.figure(figsize=(W,H))
def axin(l,t,w,h): return fig.add_axes([l/W,(H-t-h)/H,w/W,h/H])
axa=axin(0.3,0.35,6.7,2.6); axa.set_xlim(-3,tot+3); axa.set_ylim(-2.0,1.15); axa.axis('off')
for c,s in chs.items():
    axa.add_patch(Rectangle((off[c],-0.13),s,0.26,color='#DDDDDD',lw=0,zorder=1))
    axa.text(off[c]+s/2,0,c,ha='center',va='center',fontsize=7,color='#333333')
for _,r in kk.iterrows():
    a,b=sorted([vx[r.v1],vx[r.v2]]); cx=(a+b)/2; w=(b-a)/2; hgt=min(0.85,0.2+0.0026*(b-a))
    t=np.linspace(0,np.pi,80)
    axa.plot(cx+w*np.cos(t),0.13+hgt*np.sin(t),color=CLC[r.c1],lw=1.6 if not r.sat else 1.2,ls='-' if not r.sat else (0,(2,1.5)),alpha=0.95 if not r.sat else 0.8,zorder=3)
genes=sorted(set(kk.v1)|set(kk.v2),key=lambda g:vx[g]); NL=4; levels=[-1e9]*NL; LW=40
for g in genes:
    xg=vx[g]; lv=next((i for i in range(NL) if xg-LW/2>levels[i]),NL-1); levels[lv]=xg+LW/2
    ytxt=-0.35-0.38*lv
    axa.plot([xg,xg],[-0.13,ytxt+0.05],color='#999999',lw=0.4,zorder=2)
    axa.text(xg,ytxt,g,ha='center',va='top',fontsize=7,style='italic',color='#222222',bbox=dict(fc='white',ec='none',pad=0.4),zorder=4)
axa.legend(handles=[Line2D([0],[0],color='#555555',lw=1.6,label='Ks ≤ 2'),Line2D([0],[0],color='#555555',lw=1.2,ls=(0,(2,1.5)),label='Ks > 2 (saturated)')],loc='lower right',frameon=False,fontsize=7,bbox_to_anchor=(1.0,0.05))
panel_letter(axa,'a',dx=-0.03,dy=0.97)
axa.set_title('Ten paralogous VuSPL pairs, coloured by clade',fontsize=8,loc='left',pad=2)
b_t=3.15; b_h=3.45
axb=axin(1.65,b_t,1.7,b_h); axc=axin(3.5,b_t,1.0,b_h)
for ax in (axb,axc): ax.set_ylim(len(kk)-0.4,-0.6)
axb.axvspan(2,4.7,color='#EFEFEF',lw=0,zorder=0)
for i,r in kk.iterrows():
    f=CLC[r.c1]
    for ax,v in ((axb,r.Ks),(axc,r.Ka_Ks)):
        ax.plot([0,v],[i,i],color='#CCCCCC',lw=0.6,zorder=1)
        ax.scatter([v],[i],s=34,marker='o',facecolor='none' if r.sat else f,edgecolor=f,lw=1.4,zorder=3)
axb.set_yticks(yy); axb.set_yticklabels(kk.lab,fontsize=7); axb.tick_params(axis='y',length=0)
axc.set_yticks(yy); axc.set_yticklabels([]); axc.tick_params(axis='y',length=0)
axb.set_xlim(0,4.7); axb.set_xlabel('Ks',fontsize=8,labelpad=2); axb.axvline(2,color='#777777',lw=0.7,ls=':')
axb.text(2.07,len(kk)-0.55,'saturated',fontsize=7,color='#555555',va='bottom',ha='left')
axc.set_xlim(0,1.05); axc.axvline(1,color='#777777',lw=0.7,ls=':'); axc.set_xlabel('Ka/Ks',fontsize=8,labelpad=2); axc.set_xticks([0,0.5,1])
for ax in (axb,axc):
    ax.tick_params(axis='x',labelsize=7)
    for s in ('top','right'): ax.spines[s].set_visible(False)
axb.set_title('Divergence',fontsize=8,loc='left',pad=4); axc.set_title('Selection',fontsize=8,loc='left',pad=4)
panel_letter(axb,'b',dx=-0.98,dy=1.02); panel_letter(axc,'c',dx=-0.2,dy=1.02)
axd=axin(5.75,b_t,0.95,b_h)
M=cnt[['vigra','glyma']].values; n=len(cnt)
axd.imshow(M,cmap='Blues',vmin=0,vmax=8,aspect='auto')
for i in range(n):
    for j in range(2):
        v=M[i,j]; axd.text(j,i,str(v),ha='center',va='center',fontsize=7,color='white' if v>=5 else ('#333333' if v>0 else '#AAAAAA'))
axd.set_xticks([0,1]); axd.set_xticklabels(['Mung\nbean','Soy-\nbean'],fontsize=7)
axd.xaxis.tick_top(); axd.tick_params(length=0,pad=1)
axd.set_yticks(range(n)); axd.set_yticklabels(cnt.index,fontsize=7); axd.tick_params(axis='y',pad=9)
for i,c in enumerate(cnt.clade): axd.add_patch(Rectangle((-0.62,i-0.4),0.12,0.8,color=CLC[c],lw=0,clip_on=False))
for s in axd.spines.values(): s.set_visible(False)
axd.set_title('Syntenic orthologs',fontsize=8,loc='left',pad=22)
panel_letter(axd,'d',dx=-1.0,dy=1.2)
# Methods:
# 1. Paralog pairs, Ka, Ks and Ka/Ks come from the ten syntenic VuSPL pairs of the within-cowpea collinearity analysis; gene positions are locus midpoints on the 11 chromosomes.
# 2. Pairs are coloured by the Fig. 2 clade of the first gene; pairs with Ks above 2 are drawn dashed (a) or open (b, c) because synonymous sites are saturated and Ka/Ks is unreliable there.
# 3. Orthologs are the unique syntenic orthologous genes per VuSPL gene in mung bean (VC1973A) and soybean (Wm82) from the cross-species synteny table; genes are ordered by clade.
fig.savefig('Fig4_VuSPL_duplication_synteny.png',dpi=400,bbox_inches='tight')
print(render_check(fig,bbox_inches='tight',final_width_in=7.2,min_pt=7))
plt.close(fig)

