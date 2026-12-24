"""Per-breed scan: run the Debung candidate-region procedure with each other Indonesian population as the focal
population (Patemon, Alabio [3 birds], Cihateup, Mojosari, PMP Agrinak), each against the other 15 groups, and compare with Debung.
Same rules as 01_build_window_table.py + 02_candidate_regions.py: windows with >= 50 SNPs in all 15 comparisons,
negative FST -> 0, ZFST per comparison, missing pi -> 0, pseudocount = smallest non-zero pi of any group,
candidate window = top 1% mean ZFST AND top 5% mean log2(pi_other/pi_focal); adjacent windows merged.
Also reported: regions obtained when the Debung thresholds (absolute values) are applied to each focal population.
Input: data/01_fst_pi_scan (Debung FST, pi of all 16 groups), data/04_control_scan/fst (focal_vs_other).
Output: results/control_scan_summary.tsv, results/control_scan_regions.tsv"""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import glob, os
import numpy as np, pandas as pd

B = BASE; D1 = f'{B}/data/01_fst_pi_scan'; D4 = f'{B}/data/04_control_scan'; R = f'{B}/results'
MINSNP = 50
key = ['CHROM', 'BIN_START', 'BIN_END']
auto = pd.read_csv(f'{BASE}/config/autosomes.tsv', sep='\t', comment='#',
                   header=None, names=['CHROM', 'CHR'])
pi = {os.path.basename(f).split('.')[0]: pd.read_csv(f, sep='\t').set_index(key)['PI'] for f in glob.glob(f'{D1}/pi/*.windowed.pi')}
EPS = min(v[v > 0].min() for v in pi.values())
ALL = sorted(pi)


def fst_file(focal, p):
    for f in (f'{D1}/fst/{focal}_vs_{p}.windowed.weir.fst', f'{D1}/fst/{p}_vs_{focal}.windowed.weir.fst',
              f'{D4}/fst/{focal}_vs_{p}.windowed.weir.fst', f'{D4}/fst/{p}_vs_{focal}.windowed.weir.fst'):
        if os.path.exists(f): return f
    raise FileNotFoundError(f'{focal} vs {p}')


def windows(focal):
    others = [p for p in ALL if p != focal]; tab = None
    for p in others:
        d = pd.read_csv(fst_file(focal, p), sep='\t').set_index(key); d = d[d.N_VARIANTS >= MINSNP]
        fst = d.WEIGHTED_FST.clip(lower=0); z = (fst - fst.mean()) / fst.std()
        t = pd.DataFrame({f'FST_{p}': fst, f'Z_{p}': z}); tab = t if tab is None else tab.join(t, how='outer')
    tab['PI_F'] = pi[focal].reindex(tab.index).fillna(0)
    for p in others:
        tab[f'L2_{p}'] = np.log2((pi[p].reindex(tab.index).fillna(0) + EPS) / (tab.PI_F + EPS))
    tab = tab.reset_index().merge(auto, on='CHROM', how='inner')
    Z = tab[[f'Z_{p}' for p in others]]; L = tab[[f'L2_{p}' for p in others]]
    ok = Z.notna().all(axis=1) & L.notna().all(axis=1)
    tab = tab[ok].copy()
    tab['meanZ'] = Z[ok].mean(axis=1); tab['meanL2'] = L[ok].mean(axis=1)
    tab['meanFST'] = tab[[f'FST_{p}' for p in others]].mean(axis=1)
    return tab.sort_values(['CHR', 'BIN_START'])


def regions(t, cand):
    c = t[cand]; out = []
    for (chrom, ch), g in c.groupby(['CHROM', 'CHR'], sort=False):
        cur = None
        for r in g.itertuples():
            if cur and r.BIN_START <= cur['END'] + 1:
                cur['END'] = max(cur['END'], r.BIN_END); cur['z'].append(r.meanZ); cur['l'].append(r.meanL2); cur['p'].append(r.PI_F)
            else:
                if cur: out.append(cur)
                cur = dict(CHROM=chrom, CHR=ch, START=r.BIN_START, END=r.BIN_END, z=[r.meanZ], l=[r.meanL2], p=[r.PI_F])
        if cur: out.append(cur)
    return pd.DataFrame([dict(CHROM=g['CHROM'], CHR=g['CHR'], START=g['START'], END=g['END'],
                              LENGTH_KB=(g['END'] - g['START'] + 1) / 1000, PEAK_MEANZ=max(g['z']),
                              MEAN_L2=np.mean(g['l']), PI0=min(g['p']) == 0) for g in out])


FOCAL = ['DEBUNG', 'PATEMON', 'ALABIO', 'CIHATEUP', 'MOJOSARI', 'PMP']
os.makedirs(f'{R}/scan_per_breed', exist_ok=True)
deb = windows('DEBUNG'); ZT_D = deb.meanZ.quantile(.99); LT_D = deb.meanL2.quantile(.95)
rows, allreg = [], []
for f in FOCAL:
    try:
        t = deb if f == 'DEBUNG' else windows(f)
    except FileNotFoundError as e:
        print('skipped', f, '- FST files missing:', e); continue
    ZT, LT = t.meanZ.quantile(.99), t.meanL2.quantile(.95)
    reg = regions(t, (t.meanZ >= ZT) & (t.meanL2 >= LT)).sort_values('PEAK_MEANZ', ascending=False)
    regD = regions(t, (t.meanZ >= ZT_D) & (t.meanL2 >= LT_D))
    top10 = reg.head(10)
    rows.append(dict(focal=f, windows=len(t), mean_window_FST=t.meanFST.mean(), mean_pi_focal=t.PI_F.mean(),
                     windows_pi0=(t.PI_F == 0).sum(), thr_meanZ=ZT, thr_meanL2=LT,
                     cand_windows=int(((t.meanZ >= ZT) & (t.meanL2 >= LT)).sum()), regions=len(reg),
                     total_kb=reg.LENGTH_KB.sum(), regions_pi0=int(reg.PI0.sum()), max_peak_meanZ=reg.PEAK_MEANZ.max(),
                     top10_mean_peakZ=top10.PEAK_MEANZ.mean(), top10_mean_L2=top10.MEAN_L2.mean(),
                     regions_at_Debung_thresholds=len(regD), kb_at_Debung_thresholds=regD.LENGTH_KB.sum() if len(regD) else 0))
    t.assign(cand=(t.meanZ >= ZT) & (t.meanL2 >= LT))[['CHROM', 'CHR', 'BIN_START', 'BIN_END', 'PI_F', 'meanZ', 'meanL2', 'meanFST', 'cand']].to_csv(
        f'{R}/scan_per_breed/{f}_windows.tsv.gz', sep='\t', index=False, float_format='%.5g')
    reg.insert(0, 'focal', f); allreg.append(reg)
s = pd.DataFrame(rows)
s.to_csv(f'{R}/control_scan_summary.tsv', sep='\t', index=False, float_format='%.5g')
pd.concat(allreg).to_csv(f'{R}/control_scan_regions.tsv', sep='\t', index=False, float_format='%.4g')
pd.set_option('display.width', 250)
print(s.round(4).to_string(index=False))
