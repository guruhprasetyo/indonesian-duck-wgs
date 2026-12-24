"""Figure S1: number of ROH segments (NROH) vs total ROH length (SROH) per bird, and mean ROH segment length per bird
by group (82 birds; BCFtools/RoH segments >= 500 kb from the population-genomics run, article 1).
Input: data/02_roh/per_sample_roh.tsv. Output: results/figures/FigureS1.{png,pdf,tif}; results/roh_nroh_sroh_summary.tsv"""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
dc = str  # English: decimal points
from groups import ORDER, NAME, COLOR, BREED_MARKER

NAME = dict(NAME); NAME.update({'SEA': 'Vietnam & Cambodia', 'GUANGXI': 'Guangxi local breeds', 'CN_FUJIAN_LAYER': 'Fujian layers',
             'MALLARD': 'Mallard', 'SPOTBILLED': 'Spot-billed duck'})

B = BASE
d = pd.read_csv(f'{BASE}/data/02_roh/per_sample_roh.tsv', sep='\t')
d['MEANLEN'] = d.Total_Mb / d.N_ROH
INDO = ORDER[:6]; MISS = {'SEA', 'SOUTHASIA'}       # high missingness: ROH underestimated
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7.5})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw=dict(width_ratios=[1, 1.25], wspace=0.32))
o = d[~d.Population.isin(INDO)]
a.scatter(o.N_ROH, o.Total_Mb, s=16, c='#c9c9c9', edgecolors='white', linewidths=0.4, label='Other groups', zorder=2)
for g in INDO:
    x = d[d.Population == g]
    a.scatter(x.N_ROH, x.Total_Mb, s=34 if g == 'DEBUNG' else 24, marker=BREED_MARKER[g], c=COLOR[g],
              edgecolors='black' if g == 'DEBUNG' else 'white', linewidths=0.6 if g == 'DEBUNG' else 0.4,
              label=NAME[g], zorder=4 if g == 'DEBUNG' else 3)
a.set_xlabel('Number of ROH segments per bird (NROH)'); a.set_ylabel('Total ROH length per bird (SROH, Mb)')
a.set_title('(a)', loc='left', fontweight='bold')
a.legend(frameon=False, fontsize=6.3, loc='upper left', handletextpad=0.3, borderaxespad=0.2)
a.spines[['top', 'right']].set_visible(False); a.grid(alpha=0.25, lw=0.5)
# (b) mean ROH length per bird
for i, g in enumerate(ORDER):
    x = d[d.Population == g].MEANLEN
    col = COLOR[g] if g in INDO else '#9e9e9e'
    jit = (np.random.default_rng(i).random(len(x)) - 0.5) * 0.35
    b.scatter(i + jit, x, s=12, c=col, edgecolors='white', linewidths=0.3, zorder=3)
    b.plot([i - 0.3, i + 0.3], [x.mean()] * 2, color='black' if g == 'DEBUNG' else '#555', lw=1.6 if g == 'DEBUNG' else 1.0, zorder=4)
b.set_xticks(range(len(ORDER)))
b.set_xticklabels([NAME[g] + (' ‡' if g in MISS else '') for g in ORDER], rotation=55, ha='right', fontsize=6.3)
for t, g in zip(b.get_xticklabels(), ORDER):
    if g == 'DEBUNG': t.set_fontweight('bold')
b.axvspan(-0.5, 5.5, color='#f2f2f2', zorder=0)
b.set_xlim(-0.6, len(ORDER) - 0.4); b.set_ylabel('Mean ROH segment length (SROH/NROH, Mb)')
b.set_title('(b)', loc='left', fontweight='bold'); b.spines[['top', 'right']].set_visible(False); b.grid(axis='y', alpha=0.25, lw=0.5)
for ext in ('png', 'pdf'):
    fig.savefig(f'{B}/results/figures/FigureS1.{ext}', dpi=300, bbox_inches='tight')
fig.savefig(f'{B}/results/figures/FigureS1.tif', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
s = d.groupby('Population').agg(n=('Sample', 'size'), NROH=('N_ROH', 'mean'), SROH=('Total_Mb', 'mean'),
                                MEANLEN=('MEANLEN', 'mean'), MEANLEN_min=('MEANLEN', 'min'), MEANLEN_max=('MEANLEN', 'max')).reindex(ORDER)
pass
print(s.round(3).to_string())
ind = d[d.Population.isin(INDO)]
print('Indonesian r(NROH,SROH)=', stats.pearsonr(ind.N_ROH, ind.Total_Mb))
print('Debung vs other Indonesian mean length (Mann-Whitney):',
      stats.mannwhitneyu(d[d.Population == 'DEBUNG'].MEANLEN, ind[ind.Population != 'DEBUNG'].MEANLEN, alternative='greater'))
