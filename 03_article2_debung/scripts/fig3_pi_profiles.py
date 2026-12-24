"""Figure 3: nucleotide diversity (pi; 50 kb windows, 10 kb step) around three candidate regions that distinguish
Debung from Patemon: (a) chromosome 12 cluster (DB_CAND_003, 007, 012), (b) MIA2 (DB_CAND_011), (c) ZFAT (DB_CAND_010).
Groups: Debung, Patemon, mean of the other four Indonesian populations, mean of Pekin and Cherry Valley, mean of the
two wild groups. Windows without a variable site in a group = 0.
Input: data/01_fst_pi_scan/pi, results/candidate_regions_annotated.tsv, RefSeq GFF.
Output: results/figures/Figure3.{png,pdf,tif}; results/pi_profiles_summary.tsv"""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import gzip, re, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
pass  # English: decimal points

B = BASE
PI = {g: pd.read_csv(f'{B}/data/01_fst_pi_scan/pi/{g}.windowed.pi', sep='\t') for g in
      ['DEBUNG', 'PATEMON', 'ALABIO', 'CIHATEUP', 'MOJOSARI', 'PMP', 'PEKIN', 'CHERRYVALLEY', 'MALLARD', 'SPOTBILLED']}
GROUPS = [('Debung', ['DEBUNG'], '#8C510A', 2.0), ('Patemon', ['PATEMON'], '#D6604D', 1.4),
          ('Other Indonesian', ['ALABIO', 'CIHATEUP', 'MOJOSARI', 'PMP'], '#F1A340', 1.2),
          ('Pekin and Cherry Valley', ['PEKIN', 'CHERRYVALLEY'], '#4393C3', 1.2),
          ('Wild', ['MALLARD', 'SPOTBILLED'], '#7f7f7f', 1.2)]
REG = pd.read_csv(f'{B}/results/candidate_regions_annotated.tsv', sep='\t')
PANELS = [('(a)', 'NC_092598.1', 12, 9.75e6, 10.75e6, ['DB_CAND_003', 'DB_CAND_007', 'DB_CAND_012']),
          ('(b)', 'NC_092591.1', 5, 24.40e6, 25.00e6, ['DB_CAND_011']),
          ('(c)', 'NC_092588.1', 2, 7.05e6, 7.95e6, ['DB_CAND_010'])]
genes = []
with gzip.open(f'{B}/data/annotation/GCF_047663525.1_IASCAAS_PekinDuck_T2T_genomic.gff.gz', 'rt') as f:
    for line in f:
        if line.startswith('#'): continue
        c = line.split('\t')
        if len(c) < 9 or c[2] != 'gene' or 'gene_biotype=protein_coding' not in c[8]: continue
        if c[0] not in {p[1] for p in PANELS}: continue
        name = re.search(r'Name=([^;]+)', c[8]).group(1)
        genes.append((c[0], int(c[3]), int(c[4]), c[6], name))
genes = pd.DataFrame(genes, columns=['CHROM', 'S', 'E', 'STRAND', 'GENE'])


def profile(chrom, lo, hi, members):
    grid = None
    for g in members:
        x = PI[g][(PI[g].CHROM == chrom)].set_index('BIN_START')['PI']
        grid = x if grid is None else grid.add(x, fill_value=0)
    pos = np.arange(int((lo // 10000) * 10000 + 1), int(hi), 10000)
    v = grid.reindex(pos).fillna(0) / len(members) if grid is not None else pd.Series(0, index=pos)
    return pos + 25000, v.values


plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7.3})
fig = plt.figure(figsize=(7.2, 9.0))
gs = fig.add_gridspec(9, 1, height_ratios=[3.0, 1.15, 0.95] * 3, hspace=0.0, left=0.10, right=0.96, top=0.95, bottom=0.05)
AXW_IN = 0.86 * 7.2
rows = []
for k, (lab, chrom, chn, lo, hi, regs) in enumerate(PANELS):
    ax = fig.add_subplot(gs[3 * k]); axg = fig.add_subplot(gs[3 * k + 1], sharex=ax)
    R = REG[REG.REGION.isin(regs)]
    for r in R.itertuples():
        ax.axvspan(r.START / 1e6, r.END / 1e6, color='#fde0c5', zorder=0, lw=0)
        axg.axvspan(r.START / 1e6, r.END / 1e6, color='#fde0c5', zorder=0, lw=0)
    for name, mem, col, lw in GROUPS:
        p, v = profile(chrom, lo, hi, mem)
        ax.plot(p / 1e6, v * 1e3, color=col, lw=lw, label=name, zorder=3 if name == 'Debung' else 2)
        for r in R.itertuples():
            m = (p - 25000 >= r.START - 1) & (p + 25000 <= r.END)
            rows.append(dict(panel=lab, region=r.REGION, group=name, mean_pi_x1e3=float(np.mean(v[m]) * 1e3) if m.any() else np.nan))
    ax.set_ylabel('π (× 10$^{-3}$)'); ax.set_xlim(lo / 1e6, hi / 1e6); ax.set_ylim(bottom=0)
    ax.spines[['top', 'right']].set_visible(False); ax.tick_params(labelbottom=False); ax.grid(alpha=0.25, lw=0.5)
    ax.set_title(f'{lab}  Chromosome {chn}', loc='left', fontweight='bold', fontsize=7.8)
    if k == 0: ax.legend(frameon=False, fontsize=6.5, ncol=5, loc='lower center', bbox_to_anchor=(0.5, 1.10), handlelength=1.6)
    g = genes[(genes.CHROM == chrom) & (genes.E > lo) & (genes.S < hi)].sort_values('S').reset_index(drop=True)
    # gene bodies on one line; labels on up to three rows, placed greedily so that no two labels overlap
    mb_per_in = (hi - lo) / 1e6 / AXW_IN; ch_in = 0.70 * 5.6 / 72
    ends = [-1e9, -1e9, -1e9]; LY = [0.50, 0.24, -0.02]
    for r in g.itertuples():
        s0, e0 = max(r.S, lo), min(r.E, hi)
        if e0 <= s0: continue
        inreg = any((r.S < x.END) and (r.E > x.START) for x in R.itertuples())
        axg.add_patch(plt.Rectangle((s0 / 1e6, 0.80), (e0 - s0) / 1e6, 0.16, color='#e8692a' if inreg else '#b5b5b5', lw=0))
        if r.GENE.startswith('LOC'): continue
        txt = r.GENE + (' ←' if r.STRAND == '-' else ' →'); mid = (s0 + e0) / 2e6
        half = len(txt) * ch_in * mb_per_in / 2
        for j in range(3):
            if mid - half > ends[j] + 0.4 * ch_in * mb_per_in:
                ends[j] = mid + half
                axg.plot([mid, mid], [0.80, LY[j] + 0.17], color='#9a9a9a', lw=0.35)
                axg.text(mid, LY[j], txt, ha='center', va='bottom', fontsize=5.6, style='italic',
                         fontweight='bold' if inreg else 'normal', color='#a33d0b' if inreg else '#333333')
                break
    axg.set_ylim(-0.05, 1.0); axg.set_yticks([]); axg.spines[['top', 'left', 'right']].set_visible(False)
    axg.set_xlabel(f'Chromosome {chn} position (Mb)', fontsize=7)
for ext in ('png', 'pdf'):
    fig.savefig(f'{B}/results/figures/Figure3.{ext}', dpi=300, bbox_inches='tight')
fig.savefig(f'{B}/results/figures/Figure3.tif', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
s = pd.DataFrame(rows).pivot_table(index='region', columns='group', values='mean_pi_x1e3')
print(s.round(3).to_string())
