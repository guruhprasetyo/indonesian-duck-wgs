"""Figure: windowed weighted FST between Debung and each of the five other Indonesian populations (cf. Husen et al. 2026, Fig. 5).
Windows = the 89,467 analysed 50 kb windows (10 kb step); negative FST set to 0. Dashed line = 99th percentile of that pair.
Orange = Debung candidate windows (top 1% mean Z-FST and top 5% mean log2 pi ratio over 15 comparisons) that are also in
the pair's top 1% (other candidate windows keep the chromosome colour).
Labels = named protein-coding gene nearest the peak of Debung candidate regions that reach the pair's top 1%
(up to six per panel, highest FST first). LANG=id -> Indonesian labels and decimal commas. Output: results/figures/FigureS2_pairwise_fst.*; results/fst_pairs_indonesia_summary.tsv"""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import os, sys, pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ID = os.environ.get('LANG_FIG') == 'id'
if ID:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import idfmt  # noqa: F401  (decimal comma)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
B = BASE; R = f'{B}/results'
w = pd.read_csv(f'{R}/windows_debung.tsv.gz', sep='\t')
c = pd.read_csv(f'{R}/windows_composite.tsv.gz', sep='\t', usecols=['CHROM', 'CHR', 'BIN_START', 'BIN_END', 'MID', 'cand'])
t = c.merge(w[['CHROM', 'BIN_START', 'BIN_END'] + [x for x in w.columns if x.startswith('FST_')]], on=['CHROM', 'BIN_START', 'BIN_END'], how='left'); assert len(t) == 89467 and t.filter(like='FST_').notna().all().all()
reg = pd.read_csv(f'{R}/candidate_regions.tsv', sep='\t')
cg = pd.read_csv(f'{R}/candidate_genes.tsv', sep='\t'); cg = cg[(cg.BIOTYPE == 'protein_coding') & (~cg.GENE.str.startswith('LOC'))]
def main_gene(r):
    g = cg[cg.REGION == r.REGION]
    if g.empty: return ''
    d = g.apply(lambda x: 0 if x.GSTART <= r.PEAK_POS <= x.GEND else min(abs(x.GSTART - r.PEAK_POS), abs(x.GEND - r.PEAK_POS)), axis=1)
    return g.loc[d.idxmin(), 'GENE']
reg['GENE'] = [main_gene(r) for r in reg.itertuples()]
CHRCOL = ('#7d9f86', '#cdb98f'); ACC = '#f47230'; INK = '#191919'
clen = t.groupby('CHR').BIN_END.max(); gap = 8e6; off = clen.cumsum() - clen + np.arange(len(clen)) * gap
t['X'] = t.MID + t.CHR.map(off)
PAIRS = [('PATEMON', 'Patemon'), ('MOJOSARI', 'Mojosari'), ('CIHATEUP', 'Cihateup'), ('PMP', 'PMP Agrinak'), ('ALABIO', 'Alabio')]
fig, axs = plt.subplots(len(PAIRS), 1, figsize=(7.2, 9.4), sharex=True)
summ = []
for kp, (ax, (p, nm)) in enumerate(zip(axs, PAIRS)):
    f = t[f'FST_{p}'].clip(lower=0); t['F'] = f; p99 = f.quantile(0.99); mean = f.mean()
    for i, (ch, g) in enumerate(t.groupby('CHR')): ax.scatter(g.X, g.F, s=0.8, c=CHRCOL[i % 2], lw=0, rasterized=True)
    cd = t[t.cand]; top = cd[cd.F >= p99]   # orange = Debung candidate windows that are also in this pair's top 1%
    ax.scatter(top.X, top.F, s=4, c=ACC, lw=0, zorder=3, rasterized=True)
    ax.axhline(p99, color=INK, lw=0.6, ls='--')
    # Debung candidate regions reaching this pair's top 1%
    rows = []
    for r in reg.itertuples():
        s = cd[(cd.CHROM == r.CHROM) & (cd.BIN_START <= r.END) & (cd.BIN_END >= r.START)]
        if len(s) and s.F.max() >= p99: rows.append((r.REGION, r.GENE, r.CHR, s.F.max(), s.loc[s.F.idxmax(), 'X']))
    hit = pd.DataFrame(rows, columns=['REGION', 'GENE', 'CHR', 'FMAX', 'X'])
    summ.append(dict(pair=nm, mean=round(mean, 3), p99=round(p99, 3), orange_windows=len(top), regions_in_top1=len(hit),
                     cdh13=round(cd[(cd.CHROM == reg.CHROM[0]) & (cd.BIN_START <= reg.END[0]) & (cd.BIN_END >= reg.START[0])].F.max(), 3)))
    # group labelled regions on the same chromosome within 2 Mb into one label (as in Figure 1); one name per gene
    h = hit[hit.GENE != ''].sort_values('X'); grp = []
    for r in h.itertuples():
        if grp and r.CHR == grp[-1][-1].CHR and r.X - grp[-1][-1].X <= 2e6: grp[-1].append(r)
        else: grp.append([r])
    lab = []
    for g in grp:
        best = max(g, key=lambda r: r.FMAX); names = list(dict.fromkeys(r.GENE for r in sorted(g, key=lambda r: r.X)))
        lab.append(dict(TXT='–'.join(names), FMAX=best.FMAX, X=best.X))
    lab = pd.DataFrame(lab).sort_values('FMAX', ascending=False).head(6).sort_values('X') if lab else pd.DataFrame(columns=['TXT', 'FMAX', 'X'])
    ax.set_ylim(0, 1.20); YL = 1.10
    # one label row; measured label widths (data units); labels pushed apart left/right with angled leader lines
    ax.set_xlim(t.X.min() - gap, t.X.max() + gap); rend = fig.canvas.get_renderer(); inv = ax.transData.inverted()
    def width(txt):
        tt = ax.text(0, 0, txt, fontsize=6.3, style='italic'); bb = tt.get_window_extent(rend); tt.remove()
        return inv.transform((bb.x1, 0))[0] - inv.transform((bb.x0, 0))[0]
    pad = 0.008 * (t.X.max() - t.X.min()); lo0, hi0 = t.X.min() - gap, t.X.max() + gap
    L = list(lab.itertuples()); hw = [width(r.TXT) / 2 for r in L]; x = [min(max(r.X, lo0 + h), hi0 - h) for r, h in zip(L, hw)]
    for _ in range(50):
        moved = False
        for q in range(len(x) - 1):
            ov = (x[q] + hw[q] + pad) - (x[q + 1] - hw[q + 1])
            if ov > 0: x[q] -= ov / 2; x[q + 1] += ov / 2; moved = True
        x = [min(max(v, lo0 + h), hi0 - h) for v, h in zip(x, hw)]
        if not moved: break
    for r, xl in zip(L, x):
        ax.annotate(r.TXT, (r.X, r.FMAX), xytext=(xl, YL), ha='center', va='center', fontsize=6.3, style='italic',
                    arrowprops=dict(arrowstyle='-', lw=0.4, color='#777', shrinkA=2, shrinkB=1), zorder=5)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ttl = (f'({"abcde"[kp]})  Debung – {nm}')
    ax.text(0.0, 1.02, ttl, transform=ax.transAxes, fontsize=8, fontweight='bold', va='bottom')
    st = (f'Rerata = {mean:.3f}; P99 = {p99:.3f}'.replace('.', ',') if ID else f'Mean = {mean:.3f}; P99 = {p99:.3f}')
    ax.text(1.0, 1.02, st, transform=ax.transAxes, fontsize=7, ha='right', va='bottom', color='#444')
    ax.set_ylabel('F$_{\\mathrm{ST}}$ berbobot' if ID else 'Weighted F$_{\\mathrm{ST}}$'); ax.tick_params(labelsize=7)
mid = t.groupby('CHR').X.agg(lambda s: (s.min() + s.max()) / 2); SHOW = {1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 13, 15, 18, 21, 24, 27, 30, 35, 39}
axs[-1].set_xticks(mid.values); axs[-1].set_xticklabels([str(c) if c in SHOW else '' for c in mid.index], fontsize=6.5)
axs[-1].set_xlim(t.X.min() - gap, t.X.max() + gap); axs[-1].set_xlabel('Kromosom' if ID else 'Chromosome')
fig.tight_layout(h_pad=1.2)
out = f'{R}/figures/FigureS2_pairwise_fst_id' if ID else f'{R}/figures/FigureS2_pairwise_fst'
for ext in ('png', 'pdf'): fig.savefig(f'{out}.{ext}', dpi=600, bbox_inches='tight')
from PIL import Image; Image.MAX_IMAGE_PIXELS = None
Image.open(f'{out}.png').convert('RGB').save(f'{out}.tif', dpi=(600, 600), compression='tiff_lzw')
s = pd.DataFrame(summ); print(s.to_string(index=False))
if not ID: s.to_csv(f'{R}/fst_pairs_indonesia_summary.tsv', sep='\t', index=False)
