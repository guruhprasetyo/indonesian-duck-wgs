"""Figure 2: Debung ROH landscape as chromosome ideograms.
Colour = number of the five Debung birds in ROH (>= 500 kb) per 100 kb bin (maximum of the 10 kb analysis bins);
four or five birds = ROH island. Orange triangles = the 97 FST/pi candidate regions.
Input: results/roh_incidence_10kb.tsv.gz, candidate_regions_annotated.tsv. Output: results/figures/Figure2.{png,pdf,tif}"""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch; from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
R=f'{BASE}/results'
b=pd.read_csv(f'{R}/roh_incidence_10kb.tsv.gz',sep='\t'); reg=pd.read_csv(f'{R}/candidate_regions_annotated.tsv',sep='\t')
b['N']=(b.DEBUNG*5).round().astype(int); b['B100']=(b.START-1)//100000
agg=b.groupby(['CHR','B100']).N.max().reset_index(); agg['S']=agg.B100*0.1; clen=b.groupby('CHR').END.max()/1e6
RAMP={1:'#84b9f3',2:'#519ced',3:'#2370cd',4:'#1757ac',5:'#0e3d7e'}; BAR='#e6e6e6'; ACC='#f47230'
def draw(ax,chrs,xmax):
    for i,c in enumerate(chrs):
        y=len(chrs)-1-i; L=clen[c]
        ax.barh(y,L,height=.6,left=0,color=BAR,lw=0)
        g=agg[(agg.CHR==c)&(agg.N>0)]
        for n,gg in g.groupby('N'):
            ax.broken_barh(list(zip(gg.S,[0.1]*len(gg))),(y-.3,.6),facecolors=RAMP[n],lw=0)
        rc=reg[reg.CHR==c]
        ax.plot((rc.START+rc.END)/2e6,np.full(len(rc),y+.48),'v',color=ACC,ms=4,mew=0)
    ax.set_yticks(range(len(chrs))); ax.set_yticklabels([str(c) for c in chrs[::-1]],fontsize=7)
    ax.tick_params(axis='y',length=0); ax.set_xlim(0,xmax); ax.set_ylim(-.7,len(chrs)-.2); ax.set_xlabel('Position (Mb)')
fig=plt.figure(figsize=(7.2,8.4)); gs=fig.add_gridspec(2,2,height_ratios=[8,16],hspace=.18,wspace=.18)
a=fig.add_subplot(gs[0,:]); draw(a,list(range(1,9)),210)
b1=fig.add_subplot(gs[1,0]); draw(b1,list(range(9,25)),30)
b2=fig.add_subplot(gs[1,1]); draw(b2,list(range(25,40)),12)
a.set_ylabel('Chromosome'); b1.set_ylabel('Chromosome')
for ax,l in ((a,'a'),(b1,'b'),(b2,'c')): ax.text(-.06 if ax is a else -.12,1.02,l,transform=ax.transAxes,fontweight='bold',fontsize=10)
h=[Patch(color=BAR,label='0')]+[Patch(color=RAMP[n],label=f'{n}') for n in range(1,6)]
leg1=fig.legend(handles=h,title='Debung birds in ROH (of 5); 4–5 = ROH island',ncol=6,loc='upper left',bbox_to_anchor=(.08,.965),frameon=False,fontsize=7,title_fontsize=7,handlelength=1.2,columnspacing=.8)
fig.legend(handles=[Line2D([],[],marker='v',color=ACC,ls='',ms=5,label='F$_{ST}$/π candidate region')],loc='upper right',bbox_to_anchor=(.98,.955),frameon=False,fontsize=7)
for ext in ('png','pdf'): fig.savefig(f'{R}/figures/Figure2.{ext}',dpi=300,bbox_inches='tight')
fig.savefig(f'{R}/figures/Figure2.tif',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'})  # journal TIFF 600 dpi
