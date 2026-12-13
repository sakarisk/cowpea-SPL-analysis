"""Fig. 1: chromosome map, clade composition, protein properties.
Inputs: VuSPL_gene_table.csv, VuSPL_protein_properties.csv, project_VuSPL_chrom_sizes.tsv; Fig2a_clade_membership.csv and Fig3b_VuSPL_15_targets.csv (from fig2/fig3 scripts).
"""
from vuspl_common import *
apply_figure_style(sizes=(9,8,7))
vc=pd.read_csv(inp('VuSPL_gene_table.csv'))
pp=pd.read_csv(inp('VuSPL_protein_properties.csv'))
mem=pd.read_csv('Fig2a_clade_membership.csv'); mem=mem[mem.VuSPL.notna()]
t15=pd.read_csv('Fig3b_VuSPL_15_targets.csv')
chs=pd.read_csv(inp('project_VuSPL_chrom_sizes.tsv'),sep='\t',header=None,names=['chrom','size']).set_index('chrom')['size']/1e6
gd=vc.copy()
gd['mid']=(gd.start+gd.end)/2e6
gd['clade']=gd.VuSPL.map(dict(zip(mem.VuSPL,mem.clade)))
gd=gd.merge(pp[['VuSPL','NLS_in_SBP']],on='VuSPL',how='left')
gd['target']=gd.VuSPL.isin(set(t15.VuSPL))
print(len(gd),gd.target.sum(),gd.clade.isna().sum(),gd.NLS_in_SBP.value_counts().to_dict(),(gd.protein_len<560).sum())
ORDER=['SPL7','SPL13','SPL6','SPL8','SPL9/15','SPL2/10/11','SPL3/4/5','SPL1/12/14/16']
CLC=dict(zip(ORDER,['#4E79A7','#F28E2B','#59A14F','#B07AA1','#EDC948','#76B7B2','#E15759','#9C755F']))
MK=dict(zip(ORDER,['X','v','P','s','^','D','o','h']))
VERM,DARK='#D55E00','#3A3A3A'
from matplotlib.lines import Line2D
apply_figure_style(sizes=(9,8,7))
gd['trunc']=gd.NLS_in_SBP!='yes'
W,H=7.2,7.4
fig=plt.figure(figsize=(W,H))
def axin(l,t,w,h): return fig.add_axes([l/W,(H-t-h)/H,w/W,h/H])
a_t,a_h=0.3,3.7
axa=axin(0.75,a_t,6.2,a_h); nch=len(chs)
axa.set_xlim(0,68); axa.set_ylim(nch-0.2,-0.8)
for i,(c,sz) in enumerate(chs.items()):
    axa.add_patch(Rectangle((0,i-0.09),sz,0.18,color='#DDDDDD',lw=0,zorder=1))
    sub=gd[gd.chrom==c].sort_values('mid')
    if len(sub)==0:
        axa.text(sz+1,i,'no VuSPL gene',fontsize=7,color='#777777',va='center'); continue
    lab=sub.mid.values.copy(); gap=4.8
    for it in range(400):
        mv=False
        for k in range(1,len(lab)):
            if lab[k]-lab[k-1]<gap:
                d=(gap-(lab[k]-lab[k-1]))/2; lab[k-1]-=d; lab[k]+=d; mv=True
        if not mv: break
    for (_,r),lx in zip(sub.iterrows(),lab):
        col=VERM if r.target else DARK
        axa.plot([r.mid,r.mid],[i-0.16,i+0.16],color=col,lw=1.6,zorder=3)
        axa.plot([r.mid,lx],[i-0.16,i-0.36],color='#888888',lw=0.4,zorder=2)
        axa.text(lx,i-0.38,r.VuSPL,ha='center',va='bottom',fontsize=7,color=col,style='italic')
v4=gd[gd.chrom=='Vu04']; i4=list(chs.index).index('Vu04')
axa.add_patch(Rectangle((v4.mid.min()-5,i4-0.8),v4.mid.max()-v4.mid.min()+10,1.25,color='#CFE0F3',alpha=0.5,lw=0,zorder=0))
axa.set_yticks(range(nch)); axa.set_yticklabels(chs.index,fontsize=7); axa.tick_params(axis='y',length=0)
axa.set_xlabel('Position (Mb)',fontsize=8); axa.tick_params(axis='x',labelsize=7)
for s in ('left','top','right'): axa.spines[s].set_visible(False)
axa.legend(handles=[Line2D([0],[0],marker='|',ls='none',color=VERM,markersize=9,mew=1.6,label='miR156/157 target (15)'),
 Line2D([0],[0],marker='|',ls='none',color=DARK,markersize=9,mew=1.6,label='non-target (11)'),
 Rectangle((0,0),1,1,color='#CFE0F3',alpha=0.8,label='Vu04 proximal cluster')],loc='lower right',bbox_to_anchor=(1.0,0.0),frameon=False,fontsize=7)
panel_letter(axa,'a',dx=-0.1,dy=1.02)
axa.set_title('26 VuSPL genes on 10 of 11 chromosomes',fontsize=8,loc='left',pad=4)
b_t=a_t+a_h+0.6; b_h=2.0
axb=axin(1.2,b_t,1.45,b_h)
cnt=gd.groupby(['clade','target']).size().unstack(fill_value=0).reindex(ORDER).fillna(0)
y=np.arange(len(ORDER))
axb.barh(y,cnt[True],color=VERM,height=0.7,label='target')
axb.barh(y,cnt[False],left=cnt[True],color='#9A9A9A',height=0.7,label='non-target')
axb.set_yticks(y); axb.set_yticklabels(ORDER,fontsize=7); axb.set_ylim(len(ORDER)-0.4,-0.6)
axb.set_xlabel('VuSPL genes',fontsize=8,labelpad=2); axb.tick_params(axis='x',labelsize=7); axb.tick_params(axis='y',length=0)
for yy,c in zip(y,ORDER):
    axb.add_patch(Rectangle((-0.04,yy-0.3),0.03,0.6,color=CLC[c],lw=0,clip_on=False,transform=axb.get_yaxis_transform()))
for s in ('top','right'): axb.spines[s].set_visible(False)
axb.set_xlim(0,6.6)
axb.legend(frameon=False,fontsize=7,loc='upper right',handlelength=1,borderaxespad=0)
axb.set_title('Clade composition',fontsize=8,loc='left',pad=4)
panel_letter(axb,'b',dx=-0.85,dy=1.02)
axc=axin(3.6,b_t,1.7,b_h)
for c in ORDER:
    s=gd[gd.clade==c]; tr=s.trunc
    axc.scatter(s.MW_kDa[~tr],s.pI[~tr],marker=MK[c],s=24,color=CLC[c],lw=0,zorder=3)
    axc.scatter(s.MW_kDa[tr],s.pI[tr],marker=MK[c],s=40,facecolor='none',edgecolor=CLC[c],lw=1.3,zorder=3)
axc.set_xscale('log'); axc.set_xticks([20,50,100]); axc.set_xticklabels(['20','50','100']); axc.minorticks_off()
axc.set_xlabel('Molecular weight (kDa)',fontsize=8,labelpad=2); axc.set_ylabel('Isoelectric point',fontsize=8,labelpad=2)
axc.tick_params(labelsize=7); axc.margins(0.06)
for s in ('top','right'): axc.spines[s].set_visible(False)
axc.set_title('Size and pI by clade',fontsize=8,loc='left',pad=4)
panel_letter(axc,'c',dx=-0.3,dy=1.02)
axd=axin(5.85,b_t,1.15,b_h)
axd.hist(gd.protein_len,bins=np.arange(0,1201,100),color='#B5B5B5',edgecolor='white')
axd.set_xlabel('Protein length (aa)',fontsize=8,labelpad=2); axd.set_ylabel('VuSPL genes',fontsize=8,labelpad=2); axd.tick_params(labelsize=7)
axd.set_xticks([0,500,1000]); axd.set_title('Length',fontsize=8,loc='left',pad=4)
for s in ('top','right'): axd.spines[s].set_visible(False)
panel_letter(axd,'d',dx=-0.4,dy=1.02)
ly=b_t+b_h+0.65
lax=axin(0.75,ly,6.2,0.45); lax.axis('off'); lax.set_xlim(0,6.2); lax.set_ylim(0,2)
for k,c in enumerate(ORDER):
    xx=(k%4)*1.35; yy=1.4 if k<4 else 0.5
    lax.scatter(xx+0.05,yy,marker=MK[c],s=24,color=CLC[c],lw=0); lax.text(xx+0.17,yy,c,fontsize=7,va='center')
lax.scatter(5.45,1.4,marker='o',s=40,facecolor='none',edgecolor='k',lw=1.3); lax.text(5.58,1.4,'SBP lacks NLS',fontsize=7,va='center')
# Methods:
# 1. Gene positions are the midpoints of the 26 VuSPL loci in the gene table, drawn on the 11 cowpea chromosomes; labels are spread apart with leader lines where genes are close.
# 2. Clades are the eight anchor-defined clades of the Fig. 2 tree; targets are the 15 guide-strand miR156/157 targets from the Fig. 3 scan.
# 3. Molecular weight, pI and length come from the protein-property table; open symbols mark the three proteins (VuSPL11 to 13) whose SBP domain lacks the NLS.
fig.savefig('Fig1_VuSPL_family_v2.png',dpi=400,bbox_inches='tight')
print(render_check(fig,bbox_inches='tight',final_width_in=7.2,min_pt=7))
plt.close(fig)
print(gd[gd.trunc].VuSPL.tolist())

