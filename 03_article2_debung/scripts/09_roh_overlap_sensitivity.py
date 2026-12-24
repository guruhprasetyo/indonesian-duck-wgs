"""Sensitivity of the candidate-region x ROH-island overlap test (cf. Husen et al. 2026, Cogent Food Agric).
Same test as 05_roh_overlap_permutation.py: each region placed at a random position on its own chromosome (length kept),
10,000 permutations, statistic = number of regions overlapping >= 1 island; P = (n >= obs + 1)/(N + 1).
Scenarios change one element at a time; P values are adjusted with Benjamini-Hochberg across scenarios."""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import pandas as pd, numpy as np
R = f'{BASE}/results'; BIN = 10000; N = 10000
bins = pd.read_csv(f'{R}/roh_incidence_10kb.tsv.gz', sep='\t'); clen = bins.groupby('CHROM').END.max()
reg0 = pd.read_csv(f'{R}/candidate_regions.tsv', sep='\t')
win = pd.read_csv(f'{R}/windows_composite.tsv.gz', sep='\t')
ov = pd.read_csv(f'{R}/scan_per_breed/regions_overlap.tsv', sep='\t'); ov = ov[ov.focal == 'DEBUNG']

def islands(thr, minlen=100000):
    out = []
    for chrom, g in bins.groupby('CHROM', sort=False):
        on = (g.DEBUNG >= thr - 1e-9).values; idx = np.flatnonzero(np.diff(np.r_[0, on.astype(int), 0]))
        for a, b in zip(idx[::2], idx[1::2]):
            if (b - a) * BIN >= minlen: out.append((chrom, g.START.iloc[a], g.END.iloc[b - 1]))
    return pd.DataFrame(out, columns=['CHROM', 'START', 'END'])

def regions_from(zq, lq):
    zt, lt = win.meanZ.quantile(zq), win.meanL2.quantile(lq)
    c = win[(win.meanZ >= zt) & (win.meanL2 >= lt)].sort_values(['CHR', 'BIN_START']); regs = []
    for chrom, g in c.groupby('CHROM', sort=False):
        cur = None
        for r in g.itertuples():
            if cur and r.BIN_START <= cur[2] + 1: cur[2] = max(cur[2], r.BIN_END)
            else:
                if cur: regs.append(tuple(cur))
                cur = [chrom, r.BIN_START, r.BIN_END]
        regs.append(tuple(cur))
    return pd.DataFrame(regs, columns=['CHROM', 'START', 'END'])

def test(reg, isl, seed=20261129, circular=False):
    I = {c: (g.START.values, g.END.values) for c, g in isl.groupby('CHROM')}
    hit_obs = [r.CHROM in I and ((I[r.CHROM][1] >= r.START) & (I[r.CHROM][0] <= r.END)).any() for r in reg.itertuples()]
    obs = int(np.sum(hit_obs)); rng = np.random.default_rng(seed); cnt = np.zeros(N, int)
    def hits(s, e, c):
        if c not in I: return np.zeros(len(s), bool)
        a, b = I[c]; return ((e[:, None] >= a[None, :]) & (s[:, None] <= b[None, :])).any(1)
    if not circular:      # each region placed independently on its own chromosome
        for r in reg.itertuples():
            ln = r.END - r.START; s = rng.integers(1, clen[r.CHROM] - ln, N); cnt += hits(s, s + ln, r.CHROM)
    else:                 # all regions of a chromosome shifted by the same random offset (keeps their spacing; wraps at the end)
        for c, g in reg.groupby('CHROM'):
            L = clen[c]; off = rng.integers(0, L, N)
            for r in g.itertuples():
                s = (r.START - 1 + off) % L + 1; e = s + (r.END - r.START); w = e > L
                cnt += hits(s, np.minimum(e, L), c) | (w & hits(np.ones(N, int), e - L, c))
    return obs, cnt.mean(), cnt.max(), (np.sum(cnt >= obs) + 1) / (N + 1)

isl4 = islands(0.8)
key = lambda d: set(zip(d.CHROM, d.START))
spec = ov[ov.N_SHARED == 0]; spec_keys = key(spec)
S = [('S1', 'Primary: 97 regions; islands >= 4 of 5 birds, >= 100 kb', reg0, isl4),
     ('S2', 'Islands >= 3 of 5 birds', reg0, islands(0.6)),
     ('S3', 'Islands 5 of 5 birds', reg0, islands(1.0)),
     ('S4', 'CDH13 region (DB_CAND_001) excluded', reg0[reg0.REGION != 'DB_CAND_001'], isl4),
     ('S5', 'Chromosome 12 cluster (DB_CAND_003, 007, 012) excluded', reg0[~reg0.REGION.isin(['DB_CAND_003', 'DB_CAND_007', 'DB_CAND_012'])], isl4),
     ('S6', 'Candidate thresholds top 5% Z-FST and top 5% log2 pi ratio (Jiang et al. 2021)', regions_from(.95, .95), isl4),
     ('S7', 'Only regions specific to Debung among six Indonesian populations', reg0[[k in spec_keys for k in zip(reg0.CHROM, reg0.START)]], isl4),
     ('S8', 'Circular shift of all regions per chromosome (keeps clustering of regions)', reg0, isl4)]
rows = []
for sid, desc, reg, isl in S:
    obs, exp, mx, p = test(reg, isl, circular=(sid == 'S8'))
    rows.append(dict(Scenario=sid, Description=desc, Regions=len(reg), Islands=len(isl), Island_Mb=round(((isl.END - isl.START + 1).sum()) / 1e6, 1),
                     Observed=obs, Expected=round(exp, 2), Null_max=int(mx), Fold=round(obs / exp, 2), P=p))
t = pd.DataFrame(rows)
o = np.argsort(t.P.values); q = t.P.values[o] * len(t) / (np.arange(len(t)) + 1); q = np.minimum.accumulate(q[::-1])[::-1]
t.loc[t.index[o], 'q_BH'] = np.minimum(q, 1)
t.to_csv(f'{R}/roh_overlap_sensitivity.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 80); print(t.to_string(index=False))
