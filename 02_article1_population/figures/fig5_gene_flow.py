"""Fig. 5 - gene flow, in the style of Wang et al. (2026, Curr Biol, Fig. 3).
(A) TreeMix graph for the chosen m (coloured population labels, migration weight colour bar);
(B) outgroup-rooted f4(H1, H2; H3, Spot-billed duck) as Z-scores, H1-H2 = pairs of Indonesian populations,
    H3 = non-Indonesian population; star = |Z| >= 3;
(C) outgroup f3(Spot-billed duck; Indonesian pop, X) +/- 3 SE for every non-Indonesian X.
Usage: python3 fig5_gene_flow.py <run_dir> <m> [out_prefix]
"""
import csv
import itertools
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import matplotlib.cm as cm
from groups import ORDER, NAME, COLOR
import treemix_py

run, m = sys.argv[1], int(sys.argv[2])
out = sys.argv[3] if len(sys.argv) > 3 else 'Fig5_geneflow'
OUTG = 'SPOTBILLED'
INDO = ORDER[:6]
FOREIGN = [g for g in ORDER[6:] if g != OUTG]


def tsv(p):
    with open(p) as h:
        return list(csv.DictReader(h, delimiter='\t'))


best = {int(r['M']): r for r in csv.DictReader(open(f'{run}/06_treemix/best_runs.csv'))}
stem = best[m]['BestPrefix']
if not stem.startswith('/'):
    stem = f'{run}/06_treemix/{stem}'
stem = f"{run}/06_treemix/runs/{stem.split('/')[-1]}"   # files travel with the run folder
import os
if not os.path.exists(f'{stem}.vertices.gz'):           # only best/ was copied: use best/treemix_m{m}
    stem = f'{run}/06_treemix/best/treemix_m{m}'

f4 = {}
for r in tsv(f'{run}/06b_fstats/f4_outgroup_all.tsv'):
    f4[(r['P1'], r['P2'], r['P3'])] = (float(r['f4']), float(r['SE']), float(r['Z']))
f3 = {}
for r in tsv(f'{run}/06b_fstats/f3_all.tsv'):
    if r['Target'] == OUTG:
        k = frozenset((r['Source1'], r['Source2']))
        f3[k] = (float(r['f3']), float(r['SE']))

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7})
fig = plt.figure(figsize=(7.2, 9.4))
axA = fig.add_axes([0.06, 0.685, 0.86, 0.285])
caxA = fig.add_axes([0.88, 0.80, 0.013, 0.06])
axB = fig.add_axes([0.30, 0.385, 0.50, 0.235])
caxB = fig.add_axes([0.82, 0.41, 0.012, 0.17])
axSB = fig.add_axes([0.875, 0.48, 0.12, 0.11])

# (A) TreeMix
wmax, ws = treemix_py.draw(axA, stem, name=lambda s: NAME.get(s, s), color=lambda s: COLOR.get(s, '#111'),
                           bold=lambda s: s in INDO)
cb = fig.colorbar(cm.ScalarMappable(cmap=matplotlib.colors.LinearSegmentedColormap.from_list(
    'w', [matplotlib.colormaps['YlOrRd'](0.25), matplotlib.colormaps['YlOrRd'](1.0)]), norm=plt.Normalize(0, wmax)), cax=caxA)
cb.set_ticks([0, wmax]); cb.ax.tick_params(labelsize=5.5, length=2); cb.outline.set_visible(False)
caxA.set_title('Migration\nweight', fontsize=5.5, loc='left')
axA.set_title(f'A   TreeMix graph, m = {m}', loc='left', fontsize=8, fontweight='bold', x=-0.05)

# (B) f4 heatmap
pairs = list(itertools.combinations(INDO, 2))
Z = np.full((len(pairs), len(FOREIGN)), np.nan)


def get_f4(a, b, c):
    if (a, b, c) in f4:
        return f4[(a, b, c)]
    if (b, a, c) in f4:
        f, s, z = f4[(b, a, c)]
        return -f, s, -z
    return None


for i, (a, b) in enumerate(pairs):
    for j, c in enumerate(FOREIGN):
        r = get_f4(a, b, c)
        if r:
            Z[i, j] = r[2]
lim = max(3.5, np.nanmax(np.abs(Z)) if np.isfinite(Z).any() else 3.5)
im = axB.imshow(Z, cmap='RdBu_r', norm=TwoSlopeNorm(0, -lim, lim), aspect='auto')
for i in range(len(pairs)):
    for j in range(len(FOREIGN)):
        z = Z[i, j]
        if np.isfinite(z):
            axB.text(j, i, f'{z:.1f}' + ('★' if abs(z) >= 3 else ''), ha='center', va='center',
                     fontsize=4.6, color='white' if abs(z) > 0.6 * lim else '#222',
                     fontweight='bold' if abs(z) >= 3 else 'normal')
axB.set_yticks(range(len(pairs)))
axB.set_yticklabels([f'{NAME[a]} – {NAME[b]}' for a, b in pairs], fontsize=5.8)
axB.set_xticks(range(len(FOREIGN)))
axB.set_xticklabels([NAME[g] for g in FOREIGN], rotation=50, ha='right', fontsize=6)
for tl, g in zip(axB.get_xticklabels(), FOREIGN):
    tl.set_color(COLOR[g])
axB.tick_params(length=0)
for sp in axB.spines.values():
    sp.set_visible(False)
axB.set_ylabel('H1 – H2', fontsize=6.5)
cb = fig.colorbar(im, cax=caxB); cb.ax.tick_params(labelsize=5.5); cb.outline.set_visible(False)
caxB.set_title('Z', fontsize=6)
axB.set_title('B   f4(H1, H2; H3, Spot-billed duck), columns = H3', loc='left', fontsize=8, fontweight='bold', x=-0.55)
# schematic: Z > 0 -> H3 shares more drift with H1
axSB.set_xlim(0, 4); axSB.set_ylim(0, 3); axSB.set_axis_off()
for x0, x1 in [(2, 0.5), (2, 1.5), (2, 2.5), (2, 3.5)]:
    pass
axSB.plot([2, 2], [0, 0.8], color='#999', lw=2.5)
axSB.plot([2, 0.6, ], [0.8, 2.4], color='#999', lw=2.5); axSB.plot([2, 3.4], [0.8, 2.4], color='#999', lw=2.5)
axSB.plot([1.0, 1.4], [1.25, 2.4], color='#999', lw=2.5); axSB.plot([2.8, 2.4], [1.5, 2.4], color='#999', lw=2.5)
for x, t in [(0.6, 'H1'), (1.4, 'H2'), (2.4, 'H3'), (3.4, 'Out')]:
    axSB.text(x, 2.6, t, ha='center', fontsize=5.5)
axSB.annotate('', xy=(0.75, 2.05), xytext=(2.45, 2.05), arrowprops=dict(arrowstyle='->', color='#B2182B', lw=1))
axSB.text(2.0, -0.35, 'Z > 0: H3 closer to H1\nZ < 0: H3 closer to H2', ha='center', fontsize=5.2, va='top')

# (C) outgroup f3 small multiples
nC = len(INDO)
w = 0.86 / nC
axsC = [fig.add_axes([0.20 + k * (0.78 / nC), 0.05, 0.78 / nC - 0.012, 0.215]) for k in range(nC)]
others = [g for g in ORDER if g != OUTG]
for k, (ax, I) in enumerate(zip(axsC, INDO)):
    rows = [g for g in others if g != I]
    for yi, X in enumerate(rows):
        r = f3.get(frozenset((I, X)))
        if not r:
            continue
        v, se = r
        ax.errorbar(v, yi, xerr=3 * se, fmt='o', ms=2.5, color=COLOR[X], ecolor=COLOR[X], elinewidth=0.9)
    ax.set_ylim(-0.6, len(rows) - 0.4); ax.invert_yaxis()
    if k == 0:
        ax.set_yticks(range(len(rows))); ax.set_yticklabels([NAME[g] for g in rows], fontsize=5.6)
        for tl, g in zip(ax.get_yticklabels(), rows):
            tl.set_color(COLOR[g])
    else:
        ax.set_yticks(range(len(rows))); ax.set_yticklabels([])
    ax.tick_params(axis='x', labelsize=5, rotation=45); ax.tick_params(axis='y', length=0)
    ax.set_title(NAME[I], fontsize=6.5, color=COLOR[I], fontweight='bold')
    ax.grid(axis='y', color='#eee', lw=0.5)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
fig.text(0.59, 0.005, 'Outgroup f3(Spot-billed duck; Indonesian population, X)  ± 3 SE', ha='center', fontsize=6.5)
fig.text(0.01, 0.285, 'C   Shared drift with each Indonesian population (higher = closer)', fontsize=8,
         fontweight='bold')
for ext in ('png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600)
fig.savefig(f'{out}.tif', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
print(f'{out}.png  m={m}  migration weights: {", ".join(f"{x:.2f}" for x in ws)}')
