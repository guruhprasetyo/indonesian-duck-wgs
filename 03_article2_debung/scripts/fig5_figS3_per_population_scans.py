"""Figure 5 and Figure S3: per-population genome scans of the six Indonesian populations.
Figure 5: one Manhattan panel of mean Z-FST (focal population vs the other 15 groups) per population; candidate
windows in orange if their region is found only in that population among the six scans, blue if it overlaps a
candidate region of another Indonesian population; top regions labelled with the nearest named protein-coding gene.
Figure S3: matrix of overlapping candidate regions between populations.
Input: results/scan_per_breed/<FOCAL>_windows.tsv.gz and regions_overlap.tsv (07_ and 08_ scripts), RefSeq GFF.
Output: results/figures/Figure5_per_population_scan.*, FigureS3_overlap_matrix.*;
results/scan_per_breed/top_regions_per_breed.tsv"""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import gzip, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
pass  # English version for article 2: decimal points, English labels, grey chromosomes

B = BASE; R = f'{B}/results'; S = f'{R}/scan_per_breed'
ORDER = ['DEBUNG', 'PATEMON', 'ALABIO', 'CIHATEUP', 'MOJOSARI', 'PMP']
NAME = {'DEBUNG': 'Debung', 'PATEMON': 'Patemon', 'ALABIO': 'Alabio', 'CIHATEUP': 'Cihateup', 'MOJOSARI': 'Mojosari', 'PMP': 'PMP Agrinak'}
NBIRD = {'ALABIO': 3}
NLAB = 10   # label the 10 highest regions of every population (same rule for all panels)
avail = [f for f in ORDER if os.path.exists(f'{S}/{f}_windows.tsv.gz')]
if not avail: sys.exit('No per-population scan results; run 07_per_population_scans.py first.')

genes = []
with gzip.open(f'{B}/data/annotation/GCF_047663525.1_IASCAAS_PekinDuck_T2T_genomic.gff.gz', 'rt') as fh:
    for l in fh:
        if l.startswith('#'): continue
        x = l.split('\t')
        if len(x) < 9 or x[2] != 'gene' or 'gene_biotype=protein_coding' not in x[8]: continue
        n = [kv.split('=', 1)[1] for kv in x[8].strip().split(';') if kv.startswith('Name=')][0]
        if not n.startswith('LOC'): genes.append((x[0], int(x[3]), int(x[4]), n))
G = pd.DataFrame(genes, columns=['CHROM', 'S', 'E', 'GENE'])


def regions(t):
    out = []
    for (chrom, ch), g in t[t.cand].sort_values(['CHR', 'BIN_START']).groupby(['CHROM', 'CHR'], sort=False):
        cur = None
        for r in g.itertuples():
            if cur and r.BIN_START <= cur['END'] + 1: cur['END'] = max(cur['END'], r.BIN_END); cur['rows'].append(r)
            else:
                if cur: out.append(cur)
                cur = dict(CHROM=chrom, CHR=ch, START=r.BIN_START, END=r.BIN_END, rows=[r])
        if cur: out.append(cur)
    reg = pd.DataFrame([dict(CHROM=g['CHROM'], CHR=g['CHR'], START=g['START'], END=g['END'],
                             PEAK=max(r.meanZ for r in g['rows']), POS=max(g['rows'], key=lambda r: r.meanZ).MID) for g in out])
    reg = reg.sort_values('PEAK', ascending=False).reset_index(drop=True)
    lab = []
    for r in reg.itertuples():
        g = G[(G.CHROM == r.CHROM) & (G.S <= r.END) & (G.E >= r.START)]
        if len(g):
            d = [0 if s <= r.POS <= e else min(abs(s - r.POS), abs(e - r.POS)) for s, e in zip(g.S, g.E)]
            lab.append(g.GENE.iloc[int(np.argmin(d))])
        else: lab.append('')
    reg['GENE'] = lab
    return reg


from matplotlib.colors import LinearSegmentedColormap
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7.5, 'axes.spines.top': False, 'axes.spines.right': False})
import os as _os
COLOUR = True          # WARNA=1: alternating sage/tan chromosomes instead of grey
GREY = ('#7d9f86', '#cdb98f') if COLOUR else ('#8c8c8c', '#c4c4c4'); SUF = '_warna' if COLOUR else ''; UNI = '#f47230'; SHR = '#2b6cb0'; INK = '#191919'
ov = pd.read_csv(f'{S}/regions_overlap.tsv', sep='\t')
T = {f: pd.read_csv(f'{S}/{f}_windows.tsv.gz', sep='\t') for f in avail}
clen = pd.concat(T.values()).groupby('CHR').BIN_END.max(); gap = 8e6       # common x axis for all panels
off = clen.cumsum() - clen + np.arange(len(clen)) * gap
n = len(avail)
fig = plt.figure(figsize=(7.2, 1.85 * n + 0.6))
gs = fig.add_gridspec(n, 1, hspace=0.62)
axes = [fig.add_subplot(gs[0])]; axes += [fig.add_subplot(gs[i], sharex=axes[0]) for i in range(1, n)]
tops = []
for k, (f, ax) in enumerate(zip(avail, axes)):
    t = T[f]; t['MID'] = (t.BIN_START + t.BIN_END) // 2; t['X'] = t.MID + t.CHR.map(off)
    for i, (c, g) in enumerate(t.groupby('CHR')): ax.scatter(g.X, g.meanZ, s=0.8, c=GREY[i % 2], lw=0, rasterized=True)
    cd = t[t.cand].copy(); cd['shared'] = False
    for g in ov[(ov.focal == f) & (ov.N_SHARED > 0)].itertuples():
        cd.loc[(cd.CHROM == g.CHROM) & (cd.BIN_START >= g.START) & (cd.BIN_END <= g.END), 'shared'] = True
    for flag, col in ((False, UNI), (True, SHR)):
        q = cd[cd.shared == flag]; ax.scatter(q.X, q.meanZ, s=3.5, c=col, lw=0, zorder=3 + flag, rasterized=True)
    ZT = t.meanZ.quantile(.99); ax.axhline(ZT, color=INK, lw=.5, ls='--')
    reg = regions(t); reg['X'] = reg.POS + reg.CHR.map(off)
    # labels: two rows above the data, spread so they never overlap, thin leader line to the peak
    XR = (-gap, off.iloc[-1] + clen.iloc[-1] + gap); per_in = (XR[1] - XR[0]) / 6.45      # data units per inch of axis
    TIER = (4.95, 5.75); placed = {0: [], 1: []}; labs = []
    for r in reg.head(NLAB).sort_values('X').itertuples():
        if not r.GENE: continue
        w = (len(r.GENE) * 6 * 0.68 / 72 + 0.12) * per_in
        best = None
        for k2 in (0, 1):
            x0 = max(r.X, XR[0] + w / 2)
            for (a, b) in placed[k2]:
                if x0 - w / 2 < b and x0 + w / 2 > a: x0 = b + w / 2
            if best is None or abs(x0 - r.X) < abs(best[1] - r.X): best = (k2, x0)
        k2, x0 = best; x0 = min(x0, XR[1] - w / 2); placed[k2].append((x0 - w / 2, x0 + w / 2)); labs.append((r, k2, x0))
    for r, k2, x0 in labs:
        ax.plot([r.X, r.X, x0], [r.PEAK + 0.12, TIER[k2] - 0.32, TIER[k2] - 0.08], color='#7a7a7a', lw=0.4, zorder=2)
        ax.text(x0, TIER[k2], r.GENE, ha='center', va='bottom', fontsize=6, style='italic', zorder=6,
                bbox=dict(fc='white', ec='none', pad=0.4))   # leader lines pass behind the labels
    nb = NBIRD.get(f, 5); o = ov[ov.focal == f]
    ax.set_title(NAME[f], loc='left', fontsize=8, fontweight='bold' if f == 'DEBUNG' else 'normal')
    ax.set_ylim(-1.5, 6.5); ax.set_yticks([0, 2, 4]); ax.set_ylabel('Mean $Z$-F$_{\\mathrm{ST}}$')
    tops.append(reg.head(10).assign(focal=f, cand_windows=int(t.cand.sum()), n_regions=len(reg), thr_meanZ=ZT))
mid = pd.Series({c: off[c] + clen[c] / 2 for c in clen.index}); SHOW = {1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 13, 15, 18, 21, 24, 27, 30, 35, 39}
axes[-1].set_xticks(mid.values)
for ax in axes:                                              # chromosome numbers on every panel
    ax.tick_params(labelbottom=True); ax.set_xticklabels([str(c) if c in SHOW else '' for c in mid.index], fontsize=6.5)
axes[-1].set_xlabel('Chromosome'); axes[0].set_xlim(-gap, off.iloc[-1] + clen.iloc[-1] + gap)
h = [plt.Line2D([], [], ls='', marker='o', ms=3.5, color=UNI, label='Candidate region found only in that population'),
     plt.Line2D([], [], ls='', marker='o', ms=3.5, color=SHR, label='Candidate region shared with another Indonesian population'),
     plt.Line2D([], [], color=INK, lw=.6, ls='--', label='Top 1% threshold')]
axes[0].legend(handles=h, loc='lower left', bbox_to_anchor=(0.0, 1.22), ncol=3, frameon=False, fontsize=6.5, handletextpad=0.3, columnspacing=1.2)
fig.align_ylabels(axes)
for ext in ('png', 'pdf'): fig.savefig(f'{R}/figures/Figure5_per_population_scan.{ext}', dpi=300, bbox_inches='tight')
fig.savefig(f'{R}/figures/Figure5_per_population_scan.tif', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
# (b) overlap matrix: cell (row i, column j) = number of candidate regions of row population overlapping a region of column population
P = [p for p in ORDER if p in avail]; M = np.zeros((len(P), len(P)), int)
for i, a in enumerate(P):
    o = ov[ov.focal == a]
    for j, b in enumerate(P):
        M[i, j] = len(o) if i == j else o.SHARED_WITH.fillna('').str.split(',').apply(lambda s: b in s).sum()
fig2, bx = plt.subplots(figsize=(4.2, 3.9))
cm = LinearSegmentedColormap.from_list('b', ['#ffffff', '#9ec3e6', SHR])
off_d = np.where(np.eye(len(P), dtype=bool), np.nan, M.astype(float))
bx.imshow(off_d, cmap=cm, vmin=0, vmax=max(10, np.nanmax(off_d)))
for i in range(len(P)):
    for j in range(len(P)):
        if i == j:
            u = int((ov[ov.focal == P[i]].N_SHARED == 0).sum())
            bx.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, color='#f2f2f2', lw=0))
            bx.text(j, i, f'{u}/{M[i, i]}', ha='center', va='center', fontsize=6.6, color=UNI if P[i] == 'DEBUNG' else INK,
                    fontweight='bold' if P[i] == 'DEBUNG' else 'normal')
        else:
            bx.text(j, i, str(M[i, j]), ha='center', va='center', fontsize=7, color='white' if M[i, j] >= 7 else INK,
                    fontweight='bold' if 'DEBUNG' in (P[i], P[j]) else 'normal')
lab = [NAME[p] for p in P]
bx.set_xticks(range(len(P))); bx.set_yticks(range(len(P))); bx.set_xticklabels(lab, rotation=40, ha='right'); bx.set_yticklabels(lab)
for tl in bx.get_xticklabels() + bx.get_yticklabels():
    if tl.get_text() == 'Debung': tl.set_fontweight('bold')
bx.tick_params(length=0); [sp.set_visible(False) for sp in bx.spines.values()]
bx.set_xlabel('Compared population'); bx.set_ylabel('Focal population')
for ext in ('png', 'pdf'): fig2.savefig(f'{R}/figures/FigureS3_overlap_matrix.{ext}', dpi=300, bbox_inches='tight')
fig2.savefig(f'{R}/figures/FigureS3_overlap_matrix.tif', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
pass
pass
print(pd.DataFrame(M, index=P, columns=P))
