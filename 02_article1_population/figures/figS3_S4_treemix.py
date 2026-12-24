"""Supplementary TreeMix figures: (1) model selection - log-likelihood and fraction of variance explained
(Pickrell & Pritchard 2012) for m = 0..8; (2) TreeMix graphs for every m (best replicate).
Usage: python3 figS3_S4_treemix.py <run_dir> [out_prefix]   (reads <run_dir>/06_treemix/best/treemix_m{m}.*)
"""
import gzip
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from groups import ORDER, NAME, COLOR
import treemix_py

run = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else 'FigS_TreeMix'
B = f'{run}/06_treemix/best/treemix_m'
INDO = ORDER[:6]


def mat(p):
    L = [l.split() for l in gzip.open(p, 'rt')]
    names = L[0]; M = np.array([[float(x) for x in r[1:]] for r in L[1:]])
    o = np.argsort(names); return M[np.ix_(o, o)]


ms, ll, fv = [], [], []
for m in range(9):
    W, Mo = mat(f'{B}{m}.cov.gz'), mat(f'{B}{m}.modelcov.gz')
    iu = np.triu_indices(len(W), 1)
    fv.append(100 * (1 - np.var((W - Mo)[iu], ddof=1) / np.var(W[iu], ddof=1)))
    ll.append(float(open(f'{B}{m}.llik').read().split(':')[-1])); ms.append(m)

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7})
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8))
axs[0].plot(ms, ll, 'o-', color='#333', ms=4)
axs[0].set_xlabel('Migration edges (m)'); axs[0].set_ylabel('ln(likelihood)')
axs[0].set_title('(a) Model likelihood (10 replicates per m, identical)', loc='left', fontsize=7.5)
axs[1].plot(ms, fv, 'o-', color='#333', ms=4)
axs[1].axhline(99.8, color='#B2182B', ls='--', lw=0.8); axs[1].text(0.1, 99.82, '99.8%', color='#B2182B', fontsize=6, va='bottom')
axs[1].axhline(99.0, color='#888', ls=':', lw=0.8); axs[1].text(0.1, 99.02, '99%', color='#888', fontsize=6, va='bottom')
axs[1].set_xlabel('Migration edges (m)'); axs[1].set_ylabel('Variance explained (%)')
axs[1].set_title('(b) Fraction of variance explained', loc='left', fontsize=7.5)
for ax in axs:
    ax.axvline(6, color='#2166AC', lw=0.8, alpha=0.6); ax.set_xticks(ms)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
axs[1].text(6.1, min(fv) + 0.5, 'chosen m = 6', color='#2166AC', fontsize=6)
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{out}_selection.{ext}', dpi=600)
plt.close(fig)

fig, axs = plt.subplots(3, 3, figsize=(7.2, 8.4))
for m, ax in zip(range(9), axs.flat):
    treemix_py.draw(ax, f'{B}{m}', name=lambda s: NAME.get(s, s), color=lambda s: COLOR.get(s, '#111'),
                    bold=lambda s: s in INDO, fontsize=4.2, lw=0.8)
    ax.set_title(f'm = {m}   ({fv[m]:.2f}% variance)', loc='left', fontsize=6.5)
    ax.xaxis.label.set_size(5.5); ax.tick_params(labelsize=5)
fig.tight_layout(h_pad=1.0, w_pad=0.6)
for ext in ('png', 'pdf'):
    fig.savefig(f'{out}_graphs.{ext}', dpi=600)
for m in range(9):
    print(f'm{m}  lnL {ll[m]:9.2f}  variance {fv[m]:.3f}%')
