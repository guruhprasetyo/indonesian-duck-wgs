"""Figure S2: evalAdmix correlation of residuals between pairs of birds for the highest-log-likelihood ADMIXTURE
replicate at K = 2, 6, 8 and 10 (82 birds). Birds are ordered by population; black lines separate populations.
Usage: python3 figS2_evaladmix.py <run_dir> <metadata.csv> [out_prefix]
Reads <run_dir>/04c_evaladmix_bestLL/K{k}.corres.txt and samples.fam (from workflow/evaladmix_bestLL.sh).
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import ORDER, NAME, load_meta

run, meta_path = sys.argv[1], sys.argv[2]
out = sys.argv[3] if len(sys.argv) > 3 else 'FigS2'
KS = (2, 6, 8, 10)
meta = load_meta(meta_path)
E = f'{run}/04c_evaladmix_bestLL'
ids = [l.split()[1] for l in open(f'{E}/samples.fam')]
order, bounds, centres, labels = [], [0], [], []
for g in ORDER:
    idx = [i for i, s in enumerate(ids) if meta.get(s) == g]
    if not idx:
        continue
    centres.append(len(order) + (len(idx) - 1) / 2); labels.append(NAME[g])
    order += idx; bounds.append(len(order))
fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.72))
for ax, k in zip(axs.flat, KS):
    r = np.genfromtxt(f'{E}/K{k}.corres.txt', missing_values='NA', filling_values=np.nan)[np.ix_(order, order)]
    np.fill_diagonal(r, np.nan)
    im = ax.imshow(r, cmap='RdBu_r', vmin=-0.3, vmax=0.3, interpolation='nearest')
    for b in bounds[1:-1]:
        ax.axhline(b - 0.5, color='black', lw=0.4); ax.axvline(b - 0.5, color='black', lw=0.4)
    ax.set_xticks(centres); ax.set_xticklabels(labels, rotation=90, fontsize=5)
    ax.set_yticks(centres); ax.set_yticklabels(labels, fontsize=5)
    ax.set_title(f'K = {k}', loc='left', fontsize=8, fontweight='bold')
fig.subplots_adjust(left=0.16, right=0.86, top=0.97, bottom=0.15, wspace=0.6, hspace=0.6)
cax = fig.add_axes([0.9, 0.4, 0.015, 0.33])
cb = fig.colorbar(im, cax=cax); cb.set_label('Correlation of residuals', fontsize=8); cb.ax.tick_params(labelsize=8)
for ext in ('png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600, bbox_inches='tight', pad_inches=0.05)
