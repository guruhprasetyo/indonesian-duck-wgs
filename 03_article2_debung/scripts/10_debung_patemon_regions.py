"""Candidate regions that distinguish Debung from Patemon (Table S2).
A candidate region qualifies when at least one of its windows is in the top 1% of Debung-Patemon Z-FST
(>= 3.267, computed over the 89,467 analysed windows). For each region: highest Debung-Patemon Z-FST (analysed
windows) and FST, mean pi of Debung and Patemon (x 1e-3) over the 50 kb windows inside the region, mean ROH
incidence of Debung, Patemon and the other 77 birds, and the named protein-coding genes.
Input: results/candidate_regions_annotated.tsv, windows_composite.tsv.gz, windows_debung.tsv.gz.
Output: results/Debung_vs_Patemon_regions.tsv (ordered by Debung-Patemon Z-FST)."""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
R = f'{BASE}/results'
reg = pd.read_csv(f'{R}/candidate_regions_annotated.tsv', sep='\t')
wc = pd.read_csv(f'{R}/windows_composite.tsv.gz', sep='\t')
wd = pd.read_csv(f'{R}/windows_debung.tsv.gz', sep='\t')
TH = 3.267  # top 1% of Debung-Patemon Z-FST over the analysed windows
rows = []
for r in reg.itertuples():
    a = wc[(wc.CHROM == r.CHROM) & (wc.BIN_START >= r.START) & (wc.BIN_END <= r.END)]
    b = wd[(wd.CHROM == r.CHROM) & (wd.BIN_START >= r.START) & (wd.BIN_END <= r.END)]
    genes = ', '.join(sorted(r.NAMED_PROTEIN_CODING.split(', '))) if isinstance(r.NAMED_PROTEIN_CODING, str) else np.nan
    rows.append(dict(REGION=r.REGION, CHR=r.CHR, S=r.START / 1e6, E=r.END / 1e6, peakZ=r.PEAK_MEANZ,
                     zPat=a.Z_PATEMON.max(), fstPat=b.FST_PATEMON.max(),
                     piD=b.PI_DEBUNG.mean() * 1e3, piP=b.PI_PATEMON.mean() * 1e3,
                     rohD=r.ROH_INC_DEBUNG, rohP=r.ROH_INC_PATEMON, rohO=r.ROH_INC_OTHERS77, genes=genes))
t = pd.DataFrame(rows); t['vsPat'] = t.zPat >= TH
t = t[t.vsPat].sort_values('zPat', ascending=False)
t.to_csv(f'{R}/Debung_vs_Patemon_regions.tsv', sep='\t', index=False)
print(f'{len(t)} candidate regions in the top 1% of Debung-Patemon Z-FST; '
      f'{int((t.rohP <= 0.20).sum())} with <= 20% of Patemon birds in ROH')
print(t.to_string(index=False))
