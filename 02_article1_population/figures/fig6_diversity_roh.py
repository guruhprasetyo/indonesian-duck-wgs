"""Fig. 6 - genetic diversity and inbreeding per population, plus Table 2 (CSV).
(a) observed heterozygosity per bird (points) with population mean; (b) nucleotide diversity (pi, mean of
50-kb windows; relative); (c) FROH per bird; (d) mean FROH per population split by ROH length class (short ROH = older, long ROH = recent inbreeding).
Usage: python3 fig6_diversity_roh.py <run_dir> [out_prefix]
"""
import csv
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from groups import ORDER, NAME, COLOR, marker


def tsv(path):
    with open(path) as h:
        return list(csv.DictReader(h, delimiter='\t'))


run = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else 'Fig6_diversity_ROH'
ps = tsv(f'{run}/07_diversity/per_sample_heterozygosity.tsv')
pp = {r['Population']: r for r in tsv(f'{run}/07_diversity/population_heterozygosity.tsv')}
import os


def opt(path):
    return tsv(path) if os.path.exists(path) else []


pi = {r['Population']: r for r in opt(f'{run}/07_diversity/population_pi.tsv')}
rs = opt(f'{run}/08_roh/per_sample_roh.tsv')
rp = {r['Population']: r for r in opt(f'{run}/08_roh/population_roh.tsv')}
pops = [g for g in ORDER if g in pp]
HIGHMISS = {'SEA', 'SOUTHASIA'}   # public samples with 11-18% missing genotypes

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7})
fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.0))
rng = np.random.default_rng(3)


def strip(ax, rows, key, ylabel, title):
    for k, g in enumerate(pops):
        v = [float(r[key]) for r in rows if r['Population'] == g]
        ax.scatter(k + rng.uniform(-0.18, 0.18, len(v)), v, s=12, c=COLOR[g], marker=marker(g),
                   edgecolors='k', linewidths=0.3, zorder=3)
        ax.hlines(np.mean(v), k - 0.3, k + 0.3, color='k', lw=1.1, zorder=4)
    ax.axvspan(-0.5, 5.5, color='#B2182B', alpha=0.06, lw=0)
    ax.set_xticks(range(len(pops))); ax.set_xticklabels([NAME[g] for g in pops], rotation=60, ha='right',
                                                        fontsize=6)
    ax.set_xlim(-0.6, len(pops) - 0.4); ax.set_ylabel(ylabel); ax.set_title(title, loc='left', fontsize=8)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)


strip(axs[0, 0], ps, 'Het_rate', 'Heterozygosity at variable sites', '(a) Individual heterozygosity')
def waiting(ax, title):
    ax.text(0.5, 0.5, 'awaiting data', ha='center', va='center', transform=ax.transAxes, color='#999')
    ax.set_title(title, loc='left', fontsize=8); ax.set_xticks([]); ax.set_yticks([])


ax = axs[0, 1]
m = [float(pi[g]['Mean_pi']) if g in pi else np.nan for g in pops]
sd = [float(pi[g]['SD_pi']) if g in pi else np.nan for g in pops]
ax.bar(range(len(pops)), m, color=[COLOR[g] for g in pops], edgecolor='k', lw=0.3)
ax.errorbar(range(len(pops)), m, yerr=sd, fmt='none', ecolor='#444', lw=0.6, capsize=1.5)
for k, g in enumerate(pops):
    if g in HIGHMISS and g in pi:
        ax.bar(k, m[k], color='white', edgecolor=COLOR[g], hatch='////', lw=0.6, zorder=3)
        ax.text(k, m[k] + sd[k] + 0.00008, '‡', ha='center', va='bottom', fontsize=7)
if pi:
    ax.set_ylim(0, np.nanmax(np.array(m) + np.array(sd)) * 1.15)   # head-room so the note clears the error bars
    ax.text(0.99, 0.99, '‡ high missingness: pi underestimated', transform=ax.transAxes, ha='right', va='top',
            fontsize=5.5, color='#444', bbox=dict(fc='white', ec='none', pad=0.5))
if not pi:
    waiting(ax, '')
ax.axvspan(-0.5, 5.5, color='#B2182B', alpha=0.06, lw=0)
ax.set_xticks(range(len(pops))); ax.set_xticklabels([NAME[g] for g in pops], rotation=60, ha='right', fontsize=6)
ax.set_xlim(-0.6, len(pops) - 0.4); ax.set_ylabel('π (mean ± SD of 50-kb windows)')
ax.set_title('(b) Nucleotide diversity', loc='left', fontsize=8)
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)
if rs:
    strip(axs[1, 0], rs, 'FROH', 'FROH (per bird)', '(c) Genomic inbreeding (FROH)')
    top = max(float(r['FROH']) for r in rs)
    axs[1, 0].set_ylim(top=top * 1.22)
    for k, g in enumerate(pops):
        if g in HIGHMISS:
            v = max(float(r['FROH']) for r in rs if r['Population'] == g)
            axs[1, 0].text(k, v + top * 0.03, '‡', ha='center', va='bottom', fontsize=7)
    axs[1, 0].text(0.99, 0.98, '‡ high missingness: FROH may be underestimated', transform=axs[1, 0].transAxes,
                   ha='right', va='top', fontsize=5.5, color='#444')
else:
    waiting(axs[1, 0], '(c) Genomic inbreeding (FROH)')
ax = axs[1, 1]
CLS = [('le1Mb', '0.5–1 Mb'), ('1to2Mb', '1–2 Mb'), ('2to5Mb', '2–5 Mb'), ('5to10Mb', '5–10 Mb'), ('gt10Mb', '>10 Mb')]
if not rs:
    waiting(ax, '(d) FROH by ROH length class')
else:
    shades = ['#FEE5D9', '#FCAE91', '#FB6A4A', '#DE2D26', '#A50F15']
    bottom = np.zeros(len(pops))
    for (c, lab), col in zip(CLS, shades):
        v = np.array([np.mean([float(r[f'FROH_{c}']) for r in rs if r['Population'] == g]) for g in pops])
        if not v.any():          # e.g. no ROH > 10 Mb in any bird: leave the class out of the legend
            continue
        ax.bar(range(len(pops)), v, bottom=bottom, color=col, edgecolor='k', lw=0.25, label=lab,
               hatch=None)
        for k, g in enumerate(pops):
            if g in HIGHMISS:
                ax.bar(k, v[k], bottom=bottom[k], color='none', edgecolor='#555', lw=0, hatch='////')
        bottom += v
    ax.axvspan(-0.5, 5.5, color='#B2182B', alpha=0.06, lw=0)
    ax.set_xticks(range(len(pops))); ax.set_xticklabels([NAME[g] for g in pops], rotation=60, ha='right', fontsize=6)
    ax.set_xlim(-0.6, len(pops) - 0.4); ax.set_ylabel('Mean FROH')
    ax.set_title('(d) FROH by ROH length class', loc='left', fontsize=8)
    for k, g in enumerate(pops):
        if g in HIGHMISS:
            ax.text(k, bottom[k] + bottom.max() * 0.015, '‡', ha='center', va='bottom', fontsize=7)
    ax.set_ylim(0, bottom.max() * 1.28)
    ax.legend(fontsize=5.5, frameon=False, loc='upper center', ncol=5, handlelength=1.0, columnspacing=0.8,
              bbox_to_anchor=(0.5, 1.0), title='ROH length class', title_fontsize=5.8)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600)
fig.savefig(f'{out}.tif', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})

with open('Table2_diversity.csv', 'w', newline='') as h:
    w = csv.writer(h)
    w.writerow(['Population', 'N', 'HO', 'HE (unbiased)', 'FIS', 'pi (x10^-3)', 'Mean N ROH', 'FROH (mean)',
                'FROH (SD)', 'FROH >5 Mb (mean)'])
    POOLED = {'SEA', 'SOUTHASIA'}   # two countries pooled: FIS inflated by Wahlund effect
    for g in pops:
        p = pp[g]; r = rp.get(g, {})
        long_ = [float(x['FROH_5to10Mb']) + float(x['FROH_gt10Mb']) for x in rs if x['Population'] == g]
        w.writerow([NAME[g], p['N'], f"{float(p['HO']):.3f}", f"{float(p['HE_unbiased']):.3f}",
                    f"{float(p['FIS_unbiased']):.3f}" + (' †' if g in POOLED else ''),
                    (f"{1000 * float(pi[g]['Mean_pi']):.2f}" + (' ‡' if g in POOLED else '')) if g in pi else '',
                    r.get('Mean_N_ROH', ''), (f"{float(r['Mean_FROH']):.3f}" + (' ‡' if g in HIGHMISS else '')) if r else '',
                    f"{float(r['SD_FROH']):.3f}" if r else '',
                    f"{np.mean(long_):.3f}" if long_ else ''])
    w.writerow(['HO/HE computed at variable sites (no MAF filter); relative values for comparison between populations.'])
    w.writerow(['† Two countries pooled (Vietnam + Cambodia; Pakistan + Bangladesh): FIS inflated by the Wahlund effect.'])
    w.writerow(['‡ Public samples of Vietnam & Cambodia and Pakistan & Bangladesh have 11-18% missing genotypes (vs 2-7% elsewhere): pi (VCFtools) is underestimated and FROH may be underestimated (FROH correlated with the number of called sites in these groups); not compared with other populations.'])
    w.writerow(['FIS from ~5x hard-called genotypes is biased upwards in all populations; FROH (BCFtools/RoH on genotype likelihoods; ROH >= 500 kb and >= 50 SNPs) is the preferred inbreeding measure.'])
print(f'{out}.png and Table2_diversity.csv written ({len(pops)} populations)')
