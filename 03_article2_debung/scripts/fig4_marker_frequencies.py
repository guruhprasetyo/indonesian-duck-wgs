"""Figure 4: frequency of the Debung allele at diagnostic and partially diagnostic markers in the MIA2 (DB_CAND_011)
and PTPRN2 (DB_CAND_009) regions in all 16 groups. Columns = SNPs in genomic order; thin lines link each column to its
position on the gene track. Input: results/debung_markers_all.tsv.gz, candidate_genes.tsv.
Output: results/figures/Figure4.{png,pdf,tif}"""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
pass  # English: decimal points
from groups import ORDER, NAME

NAME = dict(NAME); NAME.update({'SEA': 'Vietnam & Cambodia', 'GUANGXI': 'Guangxi local breeds', 'CN_FUJIAN_LAYER': 'Fujian layers',
             'MALLARD': 'Mallard', 'SPOTBILLED': 'Spot-billed duck'})

B = BASE; R = f'{B}/results'
m = pd.read_csv(f'{R}/debung_markers_all.tsv.gz', sep='\t')
genes = pd.read_csv(f'{R}/candidate_genes.tsv', sep='\t')
REG = [('DB_CAND_011', 'a', 'MIA2 region (chromosome 5)'), ('DB_CAND_009', 'b', 'PTPRN2 region (chromosome 2)')]
CMAP = LinearSegmentedColormap.from_list('deb', ['#f4f6fa', '#b9d3f2', '#519ced', '#1757ac', '#0b2f63'])
T1, T2, INK, GENE, ACC = '#3a3a3a', '#bdbdbd', '#222', '#9a9a9a', '#e8692a'

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7})
fig = plt.figure(figsize=(7.2, 7.6))
tops = [0.955, 0.48]
for (reg, letter, title), top in zip(REG, tops):
    x = m[(m.CANDIDATE_REGION == reg) & m.TIER.str[0].isin(['1', '2'])].sort_values('POS').reset_index(drop=True)
    n = len(x)
    A = np.array([[x[f'AF_{g}'].iloc[j] for j in range(n)] for g in ORDER])
    left, width = 0.17, 0.70
    axT = fig.add_axes([left, top - 0.015, width, 0.012])            # tier strip
    axH = fig.add_axes([left, top - 0.300, width, 0.280])            # heatmap
    axG = fig.add_axes([left, top - 0.400, width, 0.055])            # gene track + position axis
    axL = fig.add_axes([left, top - 0.345, width, 0.045])            # link lines
    axT.imshow([[0 if t.startswith('1') else 1 for t in x.TIER]], aspect='auto',
               cmap=LinearSegmentedColormap.from_list('t', [T1, T2]), vmin=0, vmax=1)
    axT.set_xticks([]); axT.set_yticks([]); [s.set_visible(False) for s in axT.spines.values()]
    axT.text(-0.012, 0.5, 'Marker class', transform=axT.transAxes, ha='right', va='center', fontsize=6.3, color='#444')
    mis = x.index[x.CONSEQUENCE == 'missense'].tolist()
    if mis:
        labs = []
        for j in mis:
            aa = x.AA_CHANGE[j].split('>'); labs.append(aa[0][-1] + aa[0][:-1] + aa[1][-1])  # 301V>301I -> V301I
        xc = float(np.mean(mis))
        for j in mis:
            axT.annotate('', xy=(j, -0.5), xytext=(j, -1.9), arrowprops=dict(arrowstyle='-|>', color=ACC, lw=0.7,
                         shrinkA=0, shrinkB=0, mutation_scale=5), annotation_clip=False)
    im = axH.imshow(A, aspect='auto', cmap=CMAP, vmin=0, vmax=1, interpolation='nearest')
    axH.set_yticks(range(len(ORDER)))
    axH.set_yticklabels([NAME[g] for g in ORDER], fontsize=6.5)
    for tl, g in zip(axH.get_yticklabels(), ORDER):
        if g == 'DEBUNG': tl.set_fontweight('bold')
    axH.axhline(5.5, color='white', lw=1.6)                          # Indonesian (6) | other groups
    axH.set_xticks([]); axH.tick_params(axis='y', length=0)
    [s.set_visible(False) for s in axH.spines.values()]
    axH.set_title(f'{letter}   {title}: {int((x.TIER.str[0] == "1").sum())} diagnostic and '
                  f'{int((x.TIER.str[0] == "2").sum())} partially diagnostic markers', loc='left', fontsize=7.5,
                  x=-0.22, y=1.0 + 0.05 + (0.11 if mis else 0.0), fontweight='bold')
    # gene track over the plotted span (+/- 5 kb)
    lo, hi = x.POS.min() - 5000, x.POS.max() + 5000
    g = genes[(genes.REGION == reg) & (genes.BIOTYPE == 'protein_coding')]
    for _, r in g.iterrows():
        a0, a1 = max(r.GSTART, lo), min(r.GEND, hi)
        if a1 <= a0: continue
        axG.add_patch(plt.Rectangle((a0 / 1e6, 0.35), (a1 - a0) / 1e6, 0.3, color=GENE, lw=0))
        arrow = ' ←' if r.STRAND == '-' else ' →'
        axG.text((a0 + a1) / 2e6, 0.72, r.GENE + arrow, ha='center', va='bottom', fontsize=6, style='italic')
    axG.set_xlim(lo / 1e6, hi / 1e6); axG.set_ylim(0, 1.5); axG.set_yticks([])
    for s in ('top', 'left', 'right'): axG.spines[s].set_visible(False)
    axG.ticklabel_format(axis='x', useOffset=False); axG.set_xlabel('Position (Mb)', fontsize=7); axG.tick_params(axis='x', labelsize=6.5)
    # link lines: column centre (top) -> genomic position (bottom)
    axL.set_xlim(0, 1); axL.set_ylim(0, 1); axL.axis('off')
    for j, p in enumerate(x.POS):
        xt = (j + 0.5) / n; xb = (p / 1e6 - lo / 1e6) / ((hi - lo) / 1e6)
        axL.plot([xt, xb], [1, 0], color='#9a9a9a', lw=0.3)
cax = fig.add_axes([0.90, 0.62, 0.015, 0.20])
cb = fig.colorbar(im, cax=cax); cb.set_ticks([0, 0.5, 1]); cb.outline.set_visible(False)
cb.ax.tick_params(labelsize=6.5); cax.set_title('Frequency\nof Debung\nallele', fontsize=6.5, loc='left')
fig.legend(handles=[Patch(color=T1, label='Diagnostic marker'), Patch(color=T2, label='Partially diagnostic marker')],
           loc='upper center', bbox_to_anchor=(0.52, 0.035), ncol=2, frameon=False, fontsize=6.5, handlelength=1.0)
for ext in ('png', 'pdf'):
    fig.savefig(f'{R}/figures/Figure4.{ext}', dpi=300, bbox_inches='tight')
fig.savefig(f'{R}/figures/Figure4.tif', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
for reg, _, _ in REG:
    x = m[(m.CANDIDATE_REGION == reg) & m.TIER.str[0].isin(['1', '2'])]
    print(reg, len(x), {g: round(x[f'AF_{g}'].mean(), 3) for g in ['DEBUNG', 'PATEMON']},
          'others mean', round(np.mean([x[f'AF_{g}'].mean() for g in ORDER if g not in ('DEBUNG', 'PATEMON')]), 3),
          'others max', round(max(x[f'AF_{g}'].max() for g in ORDER if g not in ('DEBUNG',)), 3))
