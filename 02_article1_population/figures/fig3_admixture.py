"""Fig. 3 - ADMIXTURE bar plots for 84 ducks, K = KMIN..KMAX, best replicate per K.
Usage: python3 fig3_admixture.py <run_dir> <metadata_84.csv> [KMIN KMAX] [out_prefix]
Reads <run_dir>/04_admixture/best/K{k}.Q, cv_best_per_k.csv and the sample order from 02_ld/*.fam.
Cluster colours are matched across K (highest K first, then each lower K by best Q-column correlation).
"""
import csv
import glob
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from groups import ORDER, NAME, COLOR, load_meta

run, meta_path = sys.argv[1], sys.argv[2]
kmin = int(sys.argv[3]) if len(sys.argv) > 3 else 2
kmax = int(sys.argv[4]) if len(sys.argv) > 4 else 8
out = sys.argv[5] if len(sys.argv) > 5 else 'Fig3_ADMIXTURE'
meta = load_meta(meta_path)
fam = f'{run}/04c_evaladmix_bestLL/samples.fam'   # sample order of the ADMIXTURE input
ids = [l.split()[1] for l in open(fam)]
cv = {}
with open(f'{run}/04_admixture/cv_best_per_k.csv') as h:
    for r in csv.DictReader(h):
        cv[int(r['K'])] = float(r['CV_error'])
Ks = [k for k in range(kmin, kmax + 1) if k in cv]
# highest-log-likelihood replicate per K (from workflow/evaladmix_bestLL.sh)
Q = {k: np.loadtxt(f'{run}/04c_evaladmix_bestLL/K{k}.Q', ndmin=2) for k in Ks}

# sample order: by group, then by membership in the group's dominant cluster at the top K
top = Q[Ks[-1]]
order = []
for g in ORDER:
    idx = [i for i, s in enumerate(ids) if meta.get(s) == g]
    if idx:
        dom = top[idx].mean(0).argmax()
        order += sorted(idx, key=lambda i: -top[i, dom])

# colours: top K -> colour of the group with the highest mean membership (each group once)
col = {}
groups_left = [g for g in ORDER if any(meta.get(s) == g for s in ids)]
col[Ks[-1]] = [None] * Ks[-1]
for k in np.argsort(-top.max(0)):
    means = {g: top[[i for i, s in enumerate(ids) if meta.get(s) == g], k].mean() for g in groups_left}
    g = max(means, key=means.get); groups_left.remove(g); col[Ks[-1]][k] = COLOR[g]
for K in reversed(Ks[:-1]):
    M, N = Q[K], Q[K + 1] if K + 1 in Q else Q[Ks[-1]]
    pairs = sorted(((np.corrcoef(M[:, a], N[:, b])[0, 1], a, b) for a in range(K) for b in range(N.shape[1])),
                   reverse=True)
    got, used = {}, set()
    for _, a, b in pairs:
        if a in got or b in used:
            continue
        got[a] = col[K + 1 if K + 1 in col else Ks[-1]][b]; used.add(b)
    col[K] = [got[a] for a in range(K)]

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7})
fig, axs = plt.subplots(len(Ks), 1, figsize=(7.2, 0.62 * len(Ks) + 1.1), sharex=True)
axs = np.atleast_1d(axs)
x = np.arange(len(order))
bounds, labels, start = [], [], 0
for g in ORDER:
    n = sum(meta.get(ids[i]) == g for i in order)
    if n:
        bounds.append(start); labels.append((start + n / 2 - 0.5, NAME[g])); start += n
for ax, K in zip(axs, Ks):
    M = Q[K][order]; bottom = np.zeros(len(order))
    for k in range(K):
        ax.bar(x, M[:, k], bottom=bottom, color=col[K][k], width=1.0, lw=0); bottom += M[:, k]
    for b in bounds[1:]:
        ax.axvline(b - 0.5, color='white', lw=1.0)
    ax.set_ylim(0, 1); ax.set_xlim(-0.5, len(order) - 0.5); ax.set_yticks([])
    ax.set_ylabel(f'K={K}', rotation=0, ha='right', va='center', fontsize=7)
    for sp in ax.spines.values():
        sp.set_visible(False)
axs[-1].set_xticks([p for p, _ in labels]); axs[-1].set_xticklabels([n for _, n in labels], rotation=45,
                                                                      ha='right', fontsize=6.5)
axs[-1].tick_params(axis='x', length=0)
# bracket for Indonesian populations
ind_end = bounds[6] if len(bounds) > 6 else len(order)
axs[0].annotate('', xy=(-0.5, 1.12), xytext=(ind_end - 0.5, 1.12), xycoords=('data', 'axes fraction'),
                arrowprops=dict(arrowstyle='-', color='#B2182B', lw=1.5))
axs[0].text((ind_end - 1) / 2, 1.2, 'Indonesia (this study)', transform=axs[0].get_xaxis_transform(),
            ha='center', fontsize=7, color='#B2182B', fontweight='bold')
fig.tight_layout(h_pad=0.25)
for ext in ('png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600, bbox_inches='tight')
best = min(cv, key=cv.get)
print(f'{out}.png  K {Ks[0]}-{Ks[-1]}  lowest CV at K={best} ({cv[best]:.4f})')
for k in sorted(cv):
    print(f'  K={k}  CV={cv[k]:.4f}')
