"""Fig. 2 - PCA (PLINK 1.9 output).
(a, b) all ducks, PC1-PC2 and PC1-PC3; (c, d) optional PCA of the Indonesian ducks only.
Usage: python3 fig2_pca.py <run_dir> <metadata.csv> [out_prefix] [indo_pca_dir]
Reads <run_dir>/03_pca/pca.eigenvec/.eigenval and, if given, <indo_pca_dir>/pca.eigenvec/.eigenval.
% variance = eigenvalue / sum of the eigenvalues computed (PLINK top PCs).
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
dc = str   # English version for IJAS article 1: decimal points
from groups import ORDER_SPLIT as ORDER, NAME, REGION, COLOR, marker, load_meta_split as load_meta
NAME = dict(NAME); NAME.update({'SEA_KH': 'Cambodia', 'GUANGXI': 'Guangxi local breeds', 'CN_FUJIAN_LAYER': 'Fujian layers', 'SPOTBILLED': 'Spot-billed duck'})

run, meta_path = sys.argv[1], sys.argv[2]
out = sys.argv[3] if len(sys.argv) > 3 else 'Fig2_PCA'
indo_dir = sys.argv[4] if len(sys.argv) > 4 else None
meta = load_meta(meta_path)


def load(d):
    ev = [float(x) for x in open(f'{d}/pca.eigenval') if x.strip()]
    rows = [l.split() for l in open(f'{d}/pca.eigenvec') if not l.startswith('#')]
    pcs = {r[1]: [float(v) for v in r[2:]] for r in rows}
    miss = [s for s in pcs if s not in meta]
    if miss:
        sys.exit('Samples not in metadata: ' + ' '.join(miss))
    return pcs, [100 * e / sum(ev) for e in ev]


def panel(ax, pcs, pct, i, j, letter, title, big=False, labels=False):
    for g in ORDER:
        pts = [v for s, v in pcs.items() if meta[s] == g]
        if not pts:
            continue
        indo = REGION[g] == 'Indonesia'
        ax.scatter([p[i] for p in pts], [p[j] for p in pts], s=(42 if big else 34) if indo else 24,
                   marker=marker(g), c=COLOR[g], edgecolors='k' if indo else 'none', linewidths=0.4,
                   alpha=0.95, zorder=3 if indo else 2, label=f'{NAME[g]} ({len(pts)})')
        if labels:
            c = np.mean(pts, 0)
            off, ha = (labels.get(g, ((0, 9), 'center')) if isinstance(labels, dict) else ((0, 9), 'center'))
            ax.annotate(NAME[g], (c[i], c[j]), xytext=off, textcoords='offset points', ha=ha, va='center',
                        fontsize=6.5, color=COLOR[g], fontweight='bold',
                        bbox=dict(boxstyle='round,pad=0.1', fc='white', ec='none', alpha=0.7))
    ax.axhline(0, color='#ccc', lw=0.5, zorder=1); ax.axvline(0, color='#ccc', lw=0.5, zorder=1)
    ax.set_xlabel(f'PC{i + 1} ({dc(f"{pct[i]:.1f}")}%)'); ax.set_ylabel(f'PC{j + 1} ({dc(f"{pct[j]:.1f}")}%)')
    ax.tick_params(labelsize=7)
    ax.set_title(f'{letter}  {title}', loc='left', fontsize=8, fontweight='bold')
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)


plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8})
pcs, pct = load(f'{run}/03_pca')
import os
TWO = os.environ.get('PCA_PANELS', '2') == '2'   # default: Figure 2 of the article, PC1-PC2 only (a = all ducks, b = Indonesian ducks); PCA_PANELS=4 adds PC1-PC3
if indo_dir and TWO:
    ipcs, ipct = load(indo_dir)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.9))
    panel(axs[0], pcs, pct, 0, 1, '(a)', f'All ducks (n = {len(pcs)})')
    panel(axs[1], ipcs, ipct, 0, 1, '(b)', f'Indonesian ducks only (n = {len(ipcs)})', big=True,
          labels={'MOJOSARI': ((-12, 6), 'right'), 'CIHATEUP': ((12, -6), 'left'), 'ALABIO': ((0, 12), 'center'),
                  'PATEMON': ((0, 12), 'center'), 'DEBUNG': ((0, 12), 'center'), 'PMP': ((0, 14), 'center')})
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=6, fontsize=6.3, frameon=False, handletextpad=0.2,
               columnspacing=0.8, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.14, 1, 1), w_pad=2.0)
elif indo_dir:
    ipcs, ipct = load(indo_dir)
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 7.0))
    panel(axs[0, 0], pcs, pct, 0, 1, '(a)', f'All ducks (n = {len(pcs)})')
    panel(axs[0, 1], pcs, pct, 0, 2, '(b)', f'All ducks (n = {len(pcs)})')
    panel(axs[1, 0], ipcs, ipct, 0, 1, '(c)', f'Indonesian ducks only (n = {len(ipcs)})', big=True,
          labels={'MOJOSARI': ((-12, 6), 'right'), 'CIHATEUP': ((12, -6), 'left'), 'ALABIO': ((0, 12), 'center'),
                  'PATEMON': ((0, 12), 'center'), 'DEBUNG': ((0, 12), 'center'), 'PMP': ((0, 14), 'center')})
    panel(axs[1, 1], ipcs, ipct, 0, 2, '(d)', f'Indonesian ducks only (n = {len(ipcs)})', big=True,
          labels={'MOJOSARI': ((-12, 0), 'right'), 'CIHATEUP': ((14, 0), 'left'), 'ALABIO': ((0, 12), 'center'),
                  'PATEMON': ((0, 12), 'center'), 'DEBUNG': ((0, 14), 'center'), 'PMP': ((0, 14), 'center')})
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=6, fontsize=6.3, frameon=False, handletextpad=0.2,
               columnspacing=0.8, bbox_to_anchor=(0.5, -0.005))
    fig.tight_layout(rect=(0, 0.075, 1, 1), h_pad=1.5)
else:
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6))
    panel(axs[0], pcs, pct, 0, 1, '(a)', 'All ducks')
    panel(axs[1], pcs, pct, 0, 2, '(b)', 'All ducks')
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=6, fontsize=6.3, frameon=False, handletextpad=0.2,
               columnspacing=0.8, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.13, 1, 1))
for ext in ('png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600, bbox_inches='tight')
print(f'{out}.png  PC1 {pct[0]:.1f}%  PC2 {pct[1]:.1f}%  PC3 {pct[2]:.1f}%  samples {len(pcs)}')
if indo_dir:
    print(f'  Indonesian PCA: PC1 {ipct[0]:.1f}%  PC2 {ipct[1]:.1f}%  PC3 {ipct[2]:.1f}%  samples {len(ipcs)}')
