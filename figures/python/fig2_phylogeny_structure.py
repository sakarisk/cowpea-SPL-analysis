"""Fig. 2: SBP-domain tree (cowpea, soybean, M. truncatula, rice, Arabidopsis), gene structure, MEME motifs, SBP alignment.
Inputs: fig2a_tree_ML_ufboot_alrt.treefile, fig2a_tip_id_map.tsv, fig2_SBP_hits_all_species.tsv, fig2b_VuSPL_gene_structure.tsv, fig2b_VuSPL_meme.xml, fig2c_SBP_alignment_trimmed.faa, fig2c_SBP_alignment_match_states.faa, VuSPL_gene_table.csv.
Writes Fig2a_clade_membership.csv and Fig2a_clade_support.csv (read by the other figure scripts).
"""
from vuspl_common import *
import re, collections
import xml.etree.ElementTree as ET
U=None

import re, collections
import xml.etree.ElementTree as ET
# Newick parser
class N:
    def __init__(s,name=None,bl=0.0,sup=None):
        s.name=name;s.bl=bl;s.sup=sup;s.ch=[];s.par=None
def parse(txt):
    txt=txt.strip().rstrip(';'); pos=0
    def node():
        nonlocal pos
        n=N()
        if txt[pos]=='(':
            pos+=1
            while True:
                c=node(); c.par=n; n.ch.append(c)
                if txt[pos]==',': pos+=1; continue
                if txt[pos]==')': pos+=1; break
            m=re.match(r'([^:,();]*)',txt[pos:]); lab=m.group(1); pos+=len(lab)
            n.sup=lab or None
        else:
            m=re.match(r'([^:,();]*)',txt[pos:]); n.name=m.group(1); pos+=len(n.name)
        if pos<len(txt) and txt[pos]==':':
            m=re.match(r':([0-9.eE+-]+)',txt[pos:]); n.bl=float(m.group(1)); pos+=len(m.group(0))
        return n
    return node()
root=parse(open(inp('fig2a_tree_ML_ufboot_alrt.treefile')).read())
def leaves(n): 
    return [n] if not n.ch else [l for c in n.ch for l in leaves(c)]
hits=pd.read_csv(inp('fig2_SBP_hits_all_species.tsv'),sep='\t')
tm=dict(l.strip().split('\t') for l in open(inp('fig2a_tip_id_map.tsv')).read().splitlines()[1:])
def setpar(n):
    for c in n.ch: c.par=n; setpar(c)
def to_adj(root):
    adj=collections.defaultdict(list)
    def walk(n):
        for c in n.ch:
            adj[id(n)].append((c,c.bl,c.sup)); adj[id(c)].append((n,c.bl,c.sup)); walk(c)
    walk(root); return adj
def build2(n,frm,bl,sup):
    m=N(n.name,bl,sup)
    for nb,b,s in adj[id(n)]:
        if nb is frm: continue
        m.ch.append(build2(nb,n,b,s))
    if m.ch: m.name=None
    return m
def allnodes(n):
    yield n
    for c in n.ch: yield from allnodes(c)
L=leaves(root)
big=[n for n in allnodes(root) if n.ch and n.bl>0.5][0]
adj=to_adj(root)
stem=big.bl; stemsup=big.sup
inside=build2(big,big.par,stem/2,stemsup)
outside=build2(big.par,big,stem/2,stemsup)
R=N(); R.ch=[inside,outside]; setpar(R)
byname={l.name:l for l in leaves(R)}
anch={'SPL7':['AT5G18830'],'SPL13':['AT5G50570','AT5G50670'],'SPL6':['AT1G69170'],'SPL8':['AT1G02065'],
'SPL9/15':['AT2G42200','AT3G57920'],'SPL2/10/11':['AT5G43270','AT1G27360','AT1G27370'],
'SPL3/4/5':['AT2G33810','AT1G53160','AT3G15270'],'SPL14/16':['AT1G20980','AT1G76580'],'SPL1/12':['AT2G47070','AT3G60030']}
def mrca(ns):
    def anc(n):
        a=[]
        while n: a.append(n); n=n.par
        return a
    A=[anc(n) for n in ns]; s=set(A[0])
    for a in A[1:]: s&=set(a)
    return next(x for x in A[0] if x in s)
res={g:mrca([byname['At_'+a] for a in ats]) for g,ats in anch.items()}
allAt={a for v in anch.values() for a in v}
def maxclade(g):
    m=res[g]; others=allAt-set(anch[g])
    while m.par is not None:
        p=m.par
        if any(l.name.startswith('At_') and l.name[3:] in others for l in leaves(p)): break
        m=p
    return m
mx={g:maxclade(g) for g in anch}
cl={}
for g,m in mx.items():
    for l in leaves(m):
        assert l.name not in cl, l.name
        cl[l.name]=g
def readfa(p):
    d={};k=None
    for line in open(p):
        line=line.rstrip()
        if line.startswith('>'): k=line[1:].split()[0]; d[k]=''
        elif k: d[k]+=line
    return d
A=readfa(inp('fig2c_SBP_alignment_trimmed.faa')); B=readfa(inp('fig2c_SBP_alignment_match_states.faa'))
gs=pd.read_csv(inp('fig2b_VuSPL_gene_structure.tsv'),sep='\t')

# merge SPL14/16 + SPL1/12 into one clade (parent node 84.3/83)
m1=mrca([byname['At_AT1G20980'],byname['At_AT2G47070']]); print(m1.sup, len(leaves(m1)))
mx['SPL1/12/14/16']=m1; del mx['SPL14/16']; del mx['SPL1/12']
CL_ORDER=['SPL7','SPL13','SPL6','SPL8','SPL9/15','SPL2/10/11','SPL3/4/5','SPL1/12/14/16']
cl={}
for g in CL_ORDER:
    for l in leaves(mx[g]):
        assert l.name not in cl; cl[l.name]=g
un=[l.name for l in leaves(R) if l.name not in cl]; print('unassigned',un)
# contiguous check: clades' leaf order in a tree traversal; reorder children so clades are contiguous (ladderize by clade order)
def order_key(n):
    lv=leaves(n); gs=[CL_ORDER.index(cl[l.name]) if l.name in cl else 99 for l in lv]
    return min(gs)
def sortkids(n):
    for c in n.ch: sortkids(c)
    n.ch.sort(key=lambda c:(order_key(c),len(leaves(c))))
sortkids(R)
tips=leaves(R)
rows=[]
for g in CL_ORDER:
    m=mx[g]; lv=leaves(m)
    rows.append(dict(clade=g,n_tips=len(lv),Vu=sum(l.name.startswith('Vu') for l in lv),Gm=sum(l.name.startswith('Gm') for l in lv),Mt=sum(l.name.startswith('Mt') for l in lv),Os=sum(l.name.startswith('Os') for l in lv),At=sum(l.name.startswith('At') for l in lv),stem_SH_aLRT_UFBoot=m.sup or 'root-adjacent', stem_len=round(m.bl,3)))
ct=pd.DataFrame(rows); print(ct.to_string())

import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
apply_figure_style(sizes=(9,8,7))
plt.rcParams['font.family']='DejaVu Sans'

cat=pd.read_csv(inp('VuSPL_gene_table.csv'))
vu_name={ 'Vu_'+r.locus:r.VuSPL for r in cat.itertuples()}
CLC=dict(zip(CL_ORDER,['#4E79A7','#F28E2B','#59A14F','#B07AA1','#EDC948','#76B7B2','#E15759','#9C755F']))
CLC['unclassified']='#BAB0AC'
SPC={'Vu':'#D55E00','Gm':'#009E73','Mt':'#0072B2','Os':'#E69F00','At':'#CC79A7'}
SPN={'Vu':'V. unguiculata','Gm':'G. max','Mt':'M. truncatula','Os':'O. sativa','At':'A. thaliana'}

# ---- tree coordinates (phylogram, root branch clipped)
tips=leaves(R); ntip=len(tips)
for i,t in enumerate(tips): t.y=i
def sety(n):
    if n.ch:
        for c in n.ch: sety(c)
        n.y=(n.ch[0].y+n.ch[-1].y)/2
sety(R)
CLIP=0.10
def setx(n,x0):
    n.x=x0
    for c in n.ch:
        b=min(c.bl,CLIP) if n is R else c.bl
        setx(c,x0+b)
setx(R,0.0)
xmax=max(t.x for t in tips)
def supv(n):
    if not n.sup or '/' not in n.sup: return None
    a,b=n.sup.split('/'); return float(a),float(b)
segs=[];dots=[]
def draw(n):
    for c in n.ch:
        segs.append([(n.x,c.y),(c.x,c.y)])
        draw(c)
    if n.ch: segs.append([(n.x,n.ch[0].y),(n.x,n.ch[-1].y)])
draw(R)
strong=[n for n in allnodes(R) if n.ch and n is not R and supv(n) and supv(n)[0]>=80 and supv(n)[1]>=95]


# ---------- motifs & structure data
rt=ET.parse(inp('fig2b_VuSPL_meme.xml')).getroot()
sid2gene={s.get('id'):s.get('name') for s in rt.find('training_set').findall('sequence')}
slen={s.get('name'):int(s.get('length')) for s in rt.find('training_set').findall('sequence')}
NM=10
motif_sites=collections.defaultdict(list); mw={}
for m in rt.find('motifs').findall('motif')[:NM]:
    k=int(m.get('id').split('_')[1]); mw[k]=int(m.get('width'))
    for cs in m.find('contributing_sites').findall('contributing_site'):
        motif_sites[sid2gene[cs.get('sequence_id')]].append((k,int(cs.get('position'))))
gs['gene']=gs.transcript.str.extract(r'(Vigun\d+g\d+)\.\d+$')
vu_tips=[t for t in tips if t.name.startswith('Vu_')]
vu_order=[t.name[3:] for t in vu_tips]
# protein length consistency: XML vs hits
hl=hits[hits.species=='Vu'].assign(g=lambda d:d.gene.str.extract(r'(Vigun\d+g\d+)$')).set_index('g').aa
assert all(slen[g]==hl[g] for g in vu_order)
# alignment
RES=lambda s:s
Bk=B
cols=75
aa_cls={}
for a in 'AVLIMFW': aa_cls[a]='#9DB4E8'
for a in 'KR': aa_cls[a]='#E57373'
for a in 'DE': aa_cls[a]='#BA68C8'
for a in 'STNQ': aa_cls[a]='#81C784'
aa_cls['C']='#F4A582'; aa_cls['G']='#F9A94B'; aa_cls['P']='#E6D45A'; aa_cls['H']='#4DB6AC'; aa_cls['Y']='#4DB6AC'
from matplotlib.colors import to_rgb
def img(names):
    M=np.ones((len(names),cols,3))
    for i,n in enumerate(names):
        for j,ch in enumerate(Bk[n].upper()):
            if ch in aa_cls: M[i,j]=to_rgb(aa_cls[ch])
            elif ch not in '-.': M[i,j]=to_rgb('#CCCCCC')
    return M
tipnames=[t.name for t in tips]
M=img(tipnames)
# conservation: fraction identical to the column modal residue among non-gap seqs
cons=[];gapf=[]
for j in range(cols):
    c=[Bk[n][j].upper() for n in tipnames if Bk[n][j] not in '-.']
    gapf.append(1-len(c)/len(tipnames))
    cons.append(collections.Counter(c).most_common(1)[0][1]/len(c) if c else 0)
cons=np.array(cons); gapf=np.array(gapf)
ref=Bk['Vu_Vigun06g173100']
nls0=ref.upper().find('KRSC')
vu04=['Vu_Vigun04g069800','Vu_Vigun04g070166','Vu_Vigun04g070300']

Bk=A; cols=74
M=img(tipnames)
cons=np.array([collections.Counter([Bk[n][j].upper() for n in tipnames if Bk[n][j]!='-']).most_common(1)[0][1]/sum(Bk[n][j]!='-' for n in tipnames) for j in range(cols)])
nls0=Bk['Vu_Vigun06g173100'].upper().find('KRSC')
VT=[t.name[3:] for t in vu_tips]
nb=len(vu_tips)
maxlen=0
for i,g in enumerate(VT):
    d=gs[gs.gene==g]; r0=d.iloc[0]; L_=(r0.mrna_end-r0.mrna_start+1); maxlen=max(maxlen,L_)
KB=maxlen/1000
def clade_rows(g):
    ys=[t.y for t in tips if cl.get(t.name,'unclassified')==g]; return min(ys),max(ys)
MC={1:'#B2182B',2:'#EF8A62',3:'#2166AC',4:'#67A9CF',5:'#1B7837',6:'#7FBF7B',7:'#762A83',8:'#C2A5CF',9:'#8C6D31',10:'#636363'}

plt.close('all')
W,H=7.2,10.1
fig=plt.figure(figsize=(W,H))
def axin(l,t,w,h): return fig.add_axes([l/W,(H-t-h)/H,w/W,h/H])
a_t=0.2; a_h=4.0
axa=axin(0.45,a_t,6.6,a_h); axa.set_xlim(0,6.6); axa.set_ylim(ntip-0.5,-0.5); axa.axis('off')
TW=3.0; sx=lambda x: 0.05+x/xmax*TW
axa.add_collection(LineCollection([[(sx(a[0]),a[1]),(sx(b[0]),b[1])] for a,b in segs],colors='#444444',linewidths=0.5))
tipx=sx(xmax)+0.08; ppi=a_h/ntip
for t in tips:
    sp=t.name[:2]
    axa.plot([sx(t.x),tipx],[t.y,t.y],color='#BBBBBB',lw=0.3,ls=(0,(1,1.5)),zorder=0)
    axa.scatter(tipx,t.y,s=7 if sp!='Vu' else 14,color=SPC[sp],zorder=3,lw=0)
axa.scatter([sx(n.x) for n in strong],[n.y for n in strong],s=5,color='k',zorder=4,lw=0)
strip_x=tipx+1.0
for g in CL_ORDER+['unclassified']:
    y0,y1=clade_rows(g)
    axa.add_patch(Rectangle((strip_x,y0-0.45),0.12,y1-y0+0.9,color=CLC[g],lw=0))
    if g!='unclassified':
        m=mx[g]; n=len(leaves(m)); s='100/100' if g=='SPL7' else m.sup
        axa.text(strip_x+0.2,(y0+y1)/2,f'{g}  (n={n})\nstem {s}' if (y1-y0)*ppi>0.22 else f'{g} (n={n}), stem {s}',va='center',ha='left',fontsize=7)
vy=[(t.y,vu_name[t.name]) for t in tips if t.name in vu_name]
gap=0.118/ppi; pos=[y for y,_ in vy]
for it in range(400):
    moved=False
    for i in range(1,len(pos)):
        if pos[i]-pos[i-1]<gap:
            d=(gap-(pos[i]-pos[i-1]))/2; pos[i-1]-=d; pos[i]+=d; moved=True
    if not moved: break
for (y,lab),p in zip(vy,pos):
    axa.plot([tipx+0.05,tipx+0.12,tipx+0.25],[y,y,p],color=SPC['Vu'],lw=0.35,alpha=0.9)
    axa.text(tipx+0.27,p,lab,va='center',ha='left',fontsize=7,color=SPC['Vu'],fontweight='bold')
yb=ntip+2.2
axa.plot([0.05,sx(0.2)],[yb,yb],color='k',lw=0.8,clip_on=False)
axa.text(sx(0.2)+0.06,yb,'0.2 subst./site; root branch (1.22) drawn at 0.10',ha='left',va='center',fontsize=7,clip_on=False)
yl=ntip+7.0; lx=0.05
for sp in ['Vu','Gm','Mt','Os','At']:
    axa.scatter(lx,yl,s=14,color=SPC[sp],lw=0,clip_on=False)
    axa.text(lx+0.07,yl,SPN[sp],fontsize=7,va='center',ha='left',style='italic',clip_on=False)
    lx+=0.2+0.058*len(SPN[sp])
axa.scatter(lx+0.1,yl,s=5,color='k',lw=0,clip_on=False); axa.text(lx+0.17,yl,'node SH-aLRT ≥ 80 and UFBoot ≥ 95',fontsize=7,va='center',clip_on=False)
panel_letter(axa,'a',dx=-0.045,dy=1.0)
b_t=a_t+a_h+0.7; b_h=2.65; nb=len(VT)
axs=axin(1.15,b_t,2.35,b_h); axm=axin(3.9,b_t,3.15,b_h)
for ax in (axs,axm):
    ax.set_ylim(nb-0.5,-0.5); ax.set_yticks([])
    for s in ('left','top','right'): ax.spines[s].set_visible(False)
for i,g in enumerate(VT):
    d=gs[gs.gene==g]; r0=d.iloc[0]
    tr=lambda p:(r0.mrna_end-p) if r0.strand=='-' else (p-r0.mrna_start)
    L_=r0.mrna_end-r0.mrna_start+1
    axs.plot([0,L_/1000],[i,i],color='#555555',lw=0.6,zorder=1)
    for f in d.itertuples():
        if f.feature=='exon': continue
        a_,b_=sorted([tr(f.start),tr(f.end)]); b_+=1
        h=0.66 if f.feature=='CDS' else 0.32
        axs.add_patch(Rectangle((a_/1000,i-h/2),(b_-a_)/1000,h,color='#3B5B92' if f.feature=='CDS' else '#9AA9C8',lw=0,zorder=2))
    axm.plot([0,slen[g]],[i,i],color='#BBBBBB',lw=0.6,zorder=1)
    for k,p in motif_sites[g]: axm.add_patch(Rectangle((p,i-0.36),mw[k],0.72,color=MC[k],lw=0,zorder=2))
    axs.text(-0.35,i,vu_name['Vu_'+g],ha='right',va='center',fontsize=7,color=SPC['Vu'],fontweight='bold',clip_on=False)
axs.set_xlim(-0.1,KB+0.1); axm.set_xlim(-10,max(slen[g] for g in VT)+10)
axs.set_xticks([0,2,4,6,8]); axs.set_xlabel('Gene length (kb, 5′→3′)',fontsize=7,labelpad=2)
axm.set_xticks([0,200,400,600,800,1000]); axm.set_xlabel('Protein position (aa)',fontsize=7,labelpad=2)
for ax in (axs,axm): ax.tick_params(axis='x',labelsize=7,length=2,pad=1); ax.tick_params(axis='y',length=0)
axc=axin(0.45,b_t,0.12,b_h); axc.set_ylim(nb-0.5,-0.5); axc.set_xlim(0,1); axc.axis('off')
for i,g in enumerate(VT): axc.add_patch(Rectangle((0,i-0.5),1,1,color=CLC[cl['Vu_'+g]],lw=0))
ly=b_t+b_h+0.42
lax=axin(0.45,ly,6.2,0.18); lax.axis('off'); lax.set_xlim(0,6.2); lax.set_ylim(0,1)
x=0.0
for k in range(1,NM+1):
    lax.add_patch(Rectangle((x,0.25),0.13,0.5,color=MC[k],lw=0)); lax.text(x+0.17,0.5,f'M{k}',fontsize=7,va='center'); x+=0.43
x+=0.1
lax.add_patch(Rectangle((x,0.15),0.14,0.7,color='#3B5B92',lw=0)); lax.text(x+0.2,0.5,'CDS',fontsize=7,va='center'); x+=0.62
lax.add_patch(Rectangle((x,0.3),0.14,0.4,color='#9AA9C8',lw=0)); lax.text(x+0.2,0.5,'UTR',fontsize=7,va='center'); x+=0.62
lax.plot([x,x+0.2],[0.5,0.5],color='#555555',lw=0.8); lax.text(x+0.26,0.5,'intron',fontsize=7,va='center')
panel_letter(axs,'b',dx=-0.52,dy=1.03)
c_t=ly+0.42; cons_h=0.2; al_h=0.95; CW=5.15
axk=axin(0.95,c_t,CW,cons_h); axl=axin(0.95,c_t+cons_h+0.03,CW,al_h)
axl.imshow(M,aspect='auto',extent=(0.5,cols+0.5,ntip-0.5,-0.5),interpolation='nearest')
axk.bar(np.arange(1,cols+1),cons,width=1,color='#777777',lw=0); axk.set_xlim(0.5,cols+0.5); axk.set_ylim(0,1)
axk.set_xticks([]); axk.set_yticks([0,1]); axk.set_yticklabels(['0','1'],fontsize=7)
for s in ('top','right'): axk.spines[s].set_visible(False)
axk.set_ylabel('Identity',fontsize=7,labelpad=1)
axl.set_yticks([]); axl.set_xticks([1,10,20,30,40,50,60,70]); axl.set_xlim(0.5,cols+0.5)
axl.set_xlabel('SBP match state (PF03110)',fontsize=7,labelpad=2); axl.tick_params(axis='x',labelsize=7,length=2,pad=1)
for s in ('left','top','right'): axl.spines[s].set_visible(False)
axk.plot([nls0+0.6,cols+0.4],[1.28,1.28],color='#B2182B',lw=0.8,clip_on=False)
axk.text((nls0+0.6+cols)/2,1.4,'C-terminal basic region / NLS',fontsize=7,ha='center',va='bottom',color='#B2182B')
axcl=axin(0.45,c_t+cons_h+0.03,0.12,al_h); axcl.set_xlim(0,1); axcl.set_ylim(ntip-0.5,-0.5); axcl.axis('off')
axvu=axin(0.62,c_t+cons_h+0.03,0.1,al_h); axvu.set_xlim(0,1); axvu.set_ylim(ntip-0.5,-0.5); axvu.axis('off')
for i,t in enumerate(tips):
    axcl.add_patch(Rectangle((0,i-0.5),1,1,color=CLC[cl.get(t.name,'unclassified')],lw=0))
    if t.name.startswith('Vu_'): axvu.add_patch(Rectangle((0,i-0.5),1,1,color=SPC['Vu'],lw=0))
tr_idx=[tipnames.index(n) for n in vu04]; y0,y1=min(tr_idx),max(tr_idx)
axl.add_patch(Rectangle((nls0+0.5,y0-0.5),cols-nls0,y1-y0+1,fill=False,ec='#B2182B',lw=0.8,clip_on=False))
axl.text(cols+0.5+1.5,(y0+y1)/2,'VuSPL11–13:\nno NLS',fontsize=7,va='center',ha='left',color='#B2182B',clip_on=False)
panel_letter(axk,'c',dx=-0.17,dy=1.55)
ry=c_t+cons_h+0.03+al_h+0.45
rax=axin(0.95,ry,5.5,0.15); rax.axis('off'); rax.set_xlim(0,5.5); rax.set_ylim(0,1)
x=0.0
for lab,col in [('AVLIMFW','#9DB4E8'),('KR','#E57373'),('DE','#BA68C8'),('STNQ','#81C784'),('C','#F4A582'),('G','#F9A94B'),('P','#E6D45A'),('HY','#4DB6AC'),('gap','#FFFFFF')]:
    rax.add_patch(Rectangle((x,0.2),0.12,0.6,fc=col,ec='#999999' if lab=='gap' else col,lw=0.4)); rax.text(x+0.16,0.5,lab,fontsize=7,va='center'); x+=0.2+0.085*len(lab)+0.1
# Methods:
# 1. Tree: IQ-TREE ML tree of 132 SBP-domain proteins (26 cowpea, 45 soybean, 26 M. truncatula, 18 rice, 17 Arabidopsis; cowpea annotation ann2.FD7K), rooted on the long (1.22 subs/site, SH-aLRT/UFBoot 100/100) branch that separates the SPL7 group from all other SPLs; that root branch is drawn truncated.
# 2. Clades: each clade is the largest subtree that contains the Arabidopsis SPL anchors of one group (SPL7, SPL13, SPL6, SPL8, SPL9/15, SPL2/10/11, SPL3/4/5, SPL1/12/14/16) and no anchor of another group; stem support is the SH-aLRT/UFBoot value of that clade's stem branch. One rice protein (Os01g0292900) falls outside every anchored clade.
# 3. Gene structure: CDS, UTR and intron coordinates of the primary transcript from the ann2 GFF3, drawn 5' to 3' on a common kb scale.
# 4. Motifs: MEME (protein, width 6-50) run on the 26 VuSPL proteins; the 10 motifs with the lowest E-values are drawn at their contributing-site positions.
# 5. Alignment: hmmalign to Pfam PF03110 (SBP), match states only, trimAl-trimmed to 74 columns; rows follow tree order, colour = residue class, bar = share of the commonest residue per column.
fig.savefig('Fig2_VuSPL_phylogeny_structure.png',dpi=400,bbox_inches='tight')
plt.close(fig)
# clade table
tab=[]
for t in tips:
    sp=t.name.split('_')[0]; gid=t.name.split('_',1)[1]
    tab.append(dict(tree_order=t.y+1,species=sp,id=gid,VuSPL=vu_name.get(t.name,''),clade=cl.get(t.name,'unclassified')))
pd.DataFrame(tab).to_csv('Fig2a_clade_membership.csv',index=False)
ct.to_csv('Fig2a_clade_support.csv',index=False)

