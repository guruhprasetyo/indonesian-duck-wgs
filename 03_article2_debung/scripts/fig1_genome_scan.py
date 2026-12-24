"""Figure 1: genome scan for candidate selection regions in Debung ducks.
(a) Manhattan plot of mean Z-FST (Debung vs 15 groups); candidate windows in orange; the ten strongest regions are
    labelled with the named protein-coding gene nearest the peak (regions with only LOC genes are not labelled).
(b) mean log2(pi_group/pi_Debung) vs mean Z-FST with marginal histograms and thresholds.
(c) the strongest region (DB_CAND_001, CDH13) with 600 kb flanks: mean Z-FST, pi of Debung vs median pi of the
    other 15 groups, protein-coding genes.
Input: results/windows_composite.tsv.gz, windows_debung.tsv.gz, candidate_regions.tsv, candidate_genes.tsv,
thresholds.txt, RefSeq GFF. Output: results/figures/Figure1.{png,pdf,tif}"""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import pandas as pd, numpy as np, gzip, urllib.parse as up, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False})
B=BASE; R=f'{B}/results'
t=pd.read_csv(f'{R}/windows_composite.tsv.gz',sep='\t'); reg=pd.read_csv(f'{R}/candidate_regions.tsv',sep='\t')
th=dict(l.rstrip('\n').split('\t') for l in open(f'{R}/thresholds.txt'))
ZT=float(th['meanZ top 1% threshold']); LT=float(th['meanL2 top 5% threshold'])
GREY=('#8c8c8c','#c4c4c4'); CHRCOL=('#7d9f86','#cdb98f'); ACC='#f47230'; INK='#191919'; BLUE='#257de0'
fig=plt.figure(figsize=(7.2,7.6))
gs=fig.add_gridspec(2,2,height_ratios=[1.25,1.35],width_ratios=[1,1.15],hspace=.42,wspace=.38)
# ---- a: Manhattan
a=fig.add_subplot(gs[0,:])
clen=t.groupby('CHR').BIN_END.max(); gap=8e6; off=clen.cumsum()-clen+np.arange(len(clen))*gap
t['X']=t.MID+t.CHR.map(off); reg['X']=reg.PEAK_POS+reg.CHR.map(off)
for i,(c,g) in enumerate(t.groupby('CHR')): a.scatter(g.X,g.meanZ,s=1.2,c=CHRCOL[i%2],lw=0,rasterized=True)
cd=t[t.cand]; a.scatter(cd.X,cd.meanZ,s=5,c=ACC,lw=0,zorder=3,rasterized=True)
a.axhline(ZT,color=INK,lw=.6,ls='--'); a.text(t.X.max(),ZT+.05,'top 1%',ha='right',va='bottom',fontsize=7,color='#555')
mid=t.groupby('CHR').X.agg(lambda s:(s.min()+s.max())/2); SHOW={1,2,3,4,5,6,7,8,9,11,13,15,18,21,24,27,30,35,39}
a.set_xticks(mid.values); a.set_xticklabels([str(c) if c in SHOW else '' for c in mid.index],fontsize=6.5)
a.set_xlim(t.X.min()-gap,t.X.max()+gap); a.set_xlabel('Chromosome'); a.set_ylabel('Mean $Z$F$_{ST}$')
# label = region number + gene nearest to the peak (named protein-coding gene inside the region)
cg=pd.read_csv(f'{R}/candidate_genes.tsv',sep='\t'); cg=cg[(cg.BIOTYPE=='protein_coding')&(~cg.GENE.str.startswith('LOC'))]
def main_gene(r):
    g=cg[cg.REGION==r.REGION]
    if g.empty: return ''
    d=g.apply(lambda x:0 if x.GSTART<=r.PEAK_POS<=x.GEND else min(abs(x.GSTART-r.PEAK_POS),abs(x.GEND-r.PEAK_POS)),axis=1)
    return g.loc[d.idxmin(),'GENE']
top=reg.head(10).sort_values('X'); groups=[]
for r in top.itertuples():
    if groups and r.CHR==groups[-1][-1].CHR and r.X-groups[-1][-1].X<=2e6: groups[-1].append(r)   # same chromosome, <= 2 Mb apart
    else: groups.append([r])
from matplotlib.offsetbox import TextArea, HPacker, VPacker, AnnotationBbox
gap=0.075*t.X.max(); xs=[np.mean([r.X for r in g]) for g in groups]; lx=list(xs)
for k in range(len(lx)):                      # keep label centres at least 'gap' apart, inside the axis
    lo_=(lx[k-1]+gap) if k else t.X.min()+gap*0.5
    lx[k]=max(lx[k],lo_)
for k in range(len(lx)-1,-1,-1):
    hi_=(lx[k+1]-gap) if k<len(lx)-1 else t.X.max()-gap*0.5
    lx[k]=min(lx[k],hi_)
for g,x,xl in zip(groups,xs,lx):
    y=max(r.PEAK_MEANZ for r in g); rows=[]
    for r in sorted(g,key=lambda r:r.REGION):
        gn=main_gene(r)
        if gn: rows.append(TextArea(gn,textprops=dict(fontsize=6.5,style='italic')))
    if not rows: continue
    box=VPacker(children=rows,pad=0,sep=1.5,align='center')
    ab=AnnotationBbox(box,(x,y),xybox=(xl,t.meanZ.max()+0.35),xycoords='data',boxcoords='data',box_alignment=(0.5,0),frameon=False,
                      arrowprops=dict(arrowstyle='-',lw=.4,color='#999',shrinkA=0,shrinkB=2))
    a.add_artist(ab)
a.set_ylim(top=t.meanZ.max()+1.6)
# ---- b: joint plot with marginal histograms
sub=gs[1,0].subgridspec(2,2,width_ratios=[4,1],height_ratios=[1,4],wspace=.05,hspace=.05)
b=fig.add_subplot(sub[1,0]); bx=fig.add_subplot(sub[0,0],sharex=b); by=fig.add_subplot(sub[1,1],sharey=b)
b.scatter(t.meanZ,t.meanL2,s=1,c=GREY[0],lw=0,alpha=.5,rasterized=True); b.scatter(cd.meanZ,cd.meanL2,s=4,c=ACC,lw=0,rasterized=True)
b.axvline(ZT,color=INK,lw=.6,ls='--'); b.axhline(LT,color=INK,lw=.6,ls='--')
b.set_xlabel('Mean $Z$F$_{ST}$'); b.set_ylabel('Mean log$_2$($\\pi_{group}/\\pi_{Debung}$)')
bx.hist(t.meanZ,bins=80,color=GREY[0],lw=0); bx.axvline(ZT,color=INK,lw=.6,ls='--')
by.hist(t.meanL2,bins=80,color=GREY[0],lw=0,orientation='horizontal'); by.axhline(LT,color=INK,lw=.6,ls='--')
for ax in (bx,by): ax.tick_params(labelbottom=False,labelleft=False,length=0); [s.set_visible(False) for s in ax.spines.values()]
bx.text(ZT,bx.get_ylim()[1],' 1%',fontsize=6.5,va='top',color='#555'); by.text(by.get_xlim()[1],LT,'5%',fontsize=6.5,va='bottom',ha='right',color='#555')
b.text(.03,.97,f'{int(t.cand.sum())} windows\n{len(reg)} regions',transform=b.transAxes,va='top',fontsize=7,color=ACC)
# ---- c: zoom on top region
r0=reg.iloc[0]; FL=600000; lo,hi=r0.START-FL,r0.END+FL
w=pd.read_csv(f'{R}/windows_debung.tsv.gz',sep='\t'); w=w[(w.CHROM==r0.CHROM)&(w.MID>=lo)&(w.MID<=hi)].copy()
zc=[c for c in w.columns if c.startswith('Z_')]; pc=[c for c in w.columns if c.startswith('PI_') and c!='PI_DEBUNG']
w['mZ']=w[zc].mean(axis=1); w['piO']=w[pc].median(axis=1)
sc=gs[1,1].subgridspec(3,1,height_ratios=[1,1,.55],hspace=.12)
c1=fig.add_subplot(sc[0]); c2=fig.add_subplot(sc[1],sharex=c1); c3=fig.add_subplot(sc[2],sharex=c1)
for ax in (c1,c2): ax.axvspan(r0.START/1e6,r0.END/1e6,color=ACC,alpha=.15,lw=0)
c1.plot(w.MID/1e6,w.mZ,color=INK,lw=.9); c1.axhline(ZT,color=INK,lw=.6,ls='--'); c1.set_ylabel('Mean $Z$F$_{ST}$')
c2.plot(w.MID/1e6,w.piO*1e3,color=GREY[0],lw=.9,label='Other groups (median)'); c2.plot(w.MID/1e6,w.PI_DEBUNG*1e3,color=BLUE,lw=1.1,label='Debung')
c2.set_ylabel('π (×10$^{-3}$)'); c2.legend(frameon=False,fontsize=6.5,loc='upper left',handlelength=1.2)
genes=[]
with gzip.open(f'{B}/data/annotation/GCF_047663525.1_IASCAAS_PekinDuck_T2T_genomic.gff.gz','rt') as f:
    for l in f:
        if l.startswith(r0.CHROM+'\t'):
            x=l.split('\t')
            if x[2]=='gene' and int(x[4])>=lo and int(x[3])<=hi:
                at=dict(kv.split('=',1) for kv in x[8].strip().split(';') if '=' in kv)
                if at.get('gene_biotype')=='protein_coding': genes.append((int(x[3]),int(x[4]),x[6],at.get('Name','')))
# draw every protein-coding gene; label named genes >= 20 kb or overlapping the region, alternating rows
lab=[g for g in genes if not g[3].startswith('LOC') and g[1]>=r0.START and g[0]<=r0.END]   # label genes inside the candidate region only
for s,e,st,n in genes:
    c3.plot([max(s,lo)/1e6,min(e,hi)/1e6],[0,0],color='#555' if (e<r0.START or s>r0.END) else ACC,lw=4,solid_capstyle='butt')
for k,(s,e,st,n) in enumerate(sorted(lab)):
    x=(max(s,lo)+min(e,hi))/2e6; y=.55+.75*(k%2)
    c3.plot([x,x],[.15,y-.05],color='#999',lw=.4)
    c3.text(x,y,n+(' ←' if st=='-' else ' →'),ha='center',va='bottom',fontsize=6.5,style='italic')
c3.set_ylim(-.4,1.9); c3.set_yticks([]); c3.spines['left'].set_visible(False)
c3.set_xlim(lo/1e6,hi/1e6); c3.set_xlabel(f'Chromosome {int(r0.CHR)} position (Mb)')
for ax in (c1,c2): ax.tick_params(labelbottom=False)
# (no region-number title on panel c)
for ax,l,dx in ((a,'a',-.06),(bx,'b',-.25),(c1,'c',-.28)): ax.text(dx,1.02 if ax is a else 1.0,l,transform=ax.transAxes,fontweight='bold',fontsize=10)
for ext in ('png','pdf'): fig.savefig(f'{R}/figures/Figure1.{ext}',dpi=300,bbox_inches='tight')
fig.savefig(f'{R}/figures/Figure1.tif',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'})  # journal TIFF 600 dpi
print(genes)
