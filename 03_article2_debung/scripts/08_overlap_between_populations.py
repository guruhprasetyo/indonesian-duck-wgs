"""Overlap of per-breed candidate regions among the six Indonesian populations (any bp overlap on the same chromosome).
Input: results/control_scan_regions.tsv (from 07_per_population_scans.py), results/candidate_regions_annotated.tsv (Debung genes).
Output: results/scan_per_breed/overlap_summary.tsv, results/scan_per_breed/regions_overlap.tsv"""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import pandas as pd
B = BASE; S = f'{B}/results/scan_per_breed'
P = ['DEBUNG', 'PATEMON', 'ALABIO', 'CIHATEUP', 'MOJOSARI', 'PMP']
r = pd.read_csv(f'{B}/results/control_scan_regions.tsv', sep='\t')
r = r[r.focal.isin(P)].reset_index(drop=True)
shared = []
for i, x in r.iterrows():
    o = r[(r.focal != x.focal) & (r.CHROM == x.CHROM) & (r.START <= x.END) & (r.END >= x.START)].focal.unique()
    shared.append(','.join(p for p in P if p in o))
r['SHARED_WITH'] = shared; r['N_SHARED'] = [len(s.split(',')) if s else 0 for s in shared]
r.to_csv(f'{S}/regions_overlap.tsv', sep='\t', index=False)
rows = []
for f in P:
    g = r[r.focal == f]
    rows.append(dict(focal=f, regions=len(g), kb=g.LENGTH_KB.sum(), unique=(g.N_SHARED == 0).sum(),
                     unique_kb=g[g.N_SHARED == 0].LENGTH_KB.sum(), shared=(g.N_SHARED > 0).sum(),
                     **{f'with_{q}': g.SHARED_WITH.str.contains(q).sum() for q in P if q != f}))
s = pd.DataFrame(rows); s.to_csv(f'{S}/overlap_summary.tsv', sep='\t', index=False)
print(s.to_string(index=False))
