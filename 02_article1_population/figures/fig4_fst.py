"""Fig. 4 - (a) NJ tree of pairwise Weir-Cockerham FST with block-bootstrap support, rooted on
spot-billed duck; (b) FST heatmap (lower triangle) with values.
Usage: python3 fig4_fst.py <run_dir> [out_prefix]
Reads <run_dir>/05_bootstrap/fst_matrix.csv and trees/fst_NJ_bootstrap.newick (node labels = % support).
"""
import csv
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from Bio import Phylo
from groups import ORDER, NAME, COLOR

run = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else 'Fig4_FST'
d = f'{run}/05_bootstrap'

with open(f'{d}/fst_matrix.csv') as h:
    rows = list(csv.reader(h))
cols = rows[0][1:]
mat = {r[0]: dict(zip(cols, map(float, r[1:]))) for r in rows[1:]}
pops = [g for g in ORDER if g in mat]

tree = Phylo.read(f'{d}/trees/fst_NJ_bootstrap.newick', 'newick')
# support belongs to bipartitions; record them before rerooting, then reassign by leaf set
allp = frozenset(t.name for t in tree.get_terminals())
bip = {}
for c in tree.get_nonterminals():
    if c.confidence is not None:
        s = frozenset(t.name for t in c.get_terminals()); bip[s] = bip[allp - s] = c.confidence
if 'SPOTBILLED' in pops:
    tree.root_with_outgroup('SPOTBILLED')
for c in tree.get_nonterminals():
    c.confidence = bip.get(frozenset(t.name for t in c.get_terminals()))
tree.ladderize()
for c in tree.find_clades():          # NJ can give tiny negative lengths; draw them as zero
    if c.branch_length is not None and c.branch_length < 0:
        c.branch_length = 0.0
sup = [c.confidence for c in tree.get_nonterminals() if c.confidence is not None]

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7})
fig = plt.figure(figsize=(7.2, 3.9))
axt = fig.add_axes([0.01, 0.08, 0.36, 0.86])
axh = fig.add_axes([0.52, 0.20, 0.38, 0.74])
cax = fig.add_axes([0.915, 0.30, 0.012, 0.5])


def label(clade):
    return NAME.get(clade.name, clade.name) if clade.is_terminal() else ''


Phylo.draw(tree, axes=axt, do_show=False, label_func=label, branch_labels=lambda c: None,
           label_colors=lambda n: '#111')
for t in axt.texts:
    txt = t.get_text().strip()
    match = [g for g in pops if NAME[g] == txt]
    if match:
        t.set_color(COLOR[match[0]]); t.set_fontweight('bold' if match[0] in ORDER[:6] else 'normal')
    else:
        t.set_fontsize(5.5); t.set_color('#666')
# support labels drawn by hand: right-aligned, just left of each node's vertical bar
depth = tree.depths()
if not max(depth.values()):
    depth = tree.depths(unit_branch_lengths=True)
ypos = {t: i + 1 for i, t in enumerate(tree.get_terminals())}
for c in reversed(list(tree.find_clades(order='level'))):
    if not c.is_terminal():
        ypos[c] = (ypos[c.clades[0]] + ypos[c.clades[-1]]) / 2
for c in tree.get_nonterminals():
    if c is tree.root or c.confidence is None or round(c.confidence) >= 100:
        continue
    axt.text(depth[c], ypos[c] - 0.12, f'{round(c.confidence)}', ha='right', va='bottom', fontsize=5.5,
             color='#444', zorder=5)
axt.set_axis_off()
axt.set_title('(a) Neighbour-joining tree (FST)', loc='left', fontsize=8)
axt.text(0.0, -0.02, (f'All nodes: block-bootstrap support ≥ {min(sup):.1f}% (2,000 replicates)'
                     if sup and min(sup) >= 99.5 else 'Node labels: block-bootstrap support (%) where < 100'),
         transform=axt.transAxes, fontsize=5.8, color='#555')

n = len(pops)
M = np.full((n, n), np.nan)
for i, a in enumerate(pops):
    for j, b in enumerate(pops):
        if i > j:
            M[i, j] = mat[a][b]
im = axh.imshow(M, cmap='YlOrRd', vmin=0, vmax=np.nanmax(M))
for i in range(n):
    for j in range(i):
        v = M[i, j]
        axh.text(j, i, f'{v:.2f}'.lstrip('0') if v >= 0 else f'{v:.2f}', ha='center', va='center', fontsize=4.6,
                 color='white' if v > 0.6 * np.nanmax(M) else '#222')
axh.set_xticks(range(n)); axh.set_yticks(range(n))
axh.set_xticklabels([NAME[g] for g in pops], rotation=55, ha='right', fontsize=6)
axh.set_yticklabels([NAME[g] for g in pops], fontsize=6)
for tl, g in zip(axh.get_xticklabels(), pops):
    tl.set_color(COLOR[g])
for tl, g in zip(axh.get_yticklabels(), pops):
    tl.set_color(COLOR[g])
for sp in axh.spines.values():
    sp.set_visible(False)
axh.tick_params(length=0)
axh.set_title('(b) Pairwise FST', loc='left', fontsize=8)
cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=6); cb.outline.set_visible(False)
for ext in ('png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600, bbox_inches='tight')
fig.savefig(f'{out}.tif', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
indo = ORDER[:6]
vals = [mat[a][b] for i, a in enumerate(indo) for b in indo[i + 1:] if a in mat and b in mat]
print(f'{out}.png  populations {n}; FST among Indonesian populations {min(vals):.3f}-{max(vals):.3f}')
