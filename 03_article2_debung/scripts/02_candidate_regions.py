"""Debung candidate regions.
Composite statistics per window (windows with >=50 SNPs and finite pi in all 15 comparisons):
  meanZ  = mean of ZFST(Debung vs each of 15 groups)
  meanL2 = mean of log2(pi_group / pi_Debung)
Candidate window: meanZ in top 1% AND meanL2 in top 5% (high differentiation + low Debung diversity).
Overlapping/adjacent candidate windows are merged into regions DB_CAND_###, ranked by peak meanZ.
nTop1 = number of comparisons in which the window is in that comparison's top 1% ZFST."""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import pandas as pd, numpy as np
R=f'{BASE}/results'
t=pd.read_csv(f'{R}/windows_debung.tsv.gz',sep='\t')
pops=[c[2:] for c in t.columns if c.startswith('Z_')]
Z=t[[f'Z_{p}' for p in pops]]; L=t[[f'L2PIR_{p}' for p in pops]].replace([np.inf,-np.inf],np.nan)
ok=Z.notna().all(axis=1)&L.notna().all(axis=1)
t=t[ok].copy(); Z=Z[ok]; L=L[ok]
t['meanZ']=Z.mean(axis=1); t['meanL2']=L.mean(axis=1)
t['nTop1']=(Z.values>=Z.quantile(.99).values).sum(axis=1)
ZT=t.meanZ.quantile(.99); LT=t.meanL2.quantile(.95)
t['cand']=(t.meanZ>=ZT)&(t.meanL2>=LT)
t[['CHROM','CHR','BIN_START','BIN_END','MID','PI_DEBUNG','meanZ','meanL2','nTop1','cand']+[f'Z_{p}' for p in pops]].to_csv(f'{R}/windows_composite.tsv.gz',sep='\t',index=False,float_format='%.5g')
c=t[t.cand].sort_values(['CHR','BIN_START'])
regs=[]
for (chrom,ch),g in c.groupby(['CHROM','CHR'],sort=False):
    cur=None
    for r in g.itertuples():
        if cur and r.BIN_START<=cur['END']+1: cur['END']=max(cur['END'],r.BIN_END); cur['rows'].append(r)
        else:
            if cur: regs.append(cur)
            cur=dict(CHROM=chrom,CHR=ch,START=r.BIN_START,END=r.BIN_END,rows=[r])
    regs.append(cur)
out=[]
for g in regs:
    rows=g['rows']
    out.append(dict(CHROM=g['CHROM'],CHR=g['CHR'],START=g['START'],END=g['END'],LENGTH_KB=(g['END']-g['START']+1)/1000,
        N_WINDOWS=len(rows),PEAK_MEANZ=max(r.meanZ for r in rows),MEAN_L2PIR=np.mean([r.meanL2 for r in rows]),
        MIN_PI_DEBUNG=min(r.PI_DEBUNG for r in rows),MAX_NTOP1=max(r.nTop1 for r in rows),
        PEAK_POS=max(rows,key=lambda r:r.meanZ).MID))
reg=pd.DataFrame(out).sort_values('PEAK_MEANZ',ascending=False).reset_index(drop=True)
reg.insert(0,'REGION',[f'DB_CAND_{i+1:03d}' for i in range(len(reg))])
reg.to_csv(f'{R}/candidate_regions.tsv',sep='\t',index=False,float_format='%.4g')
with open(f'{R}/thresholds.txt','w') as f:
    f.write(f'windows used\t{len(t)}\nmeanZ top 1% threshold\t{ZT:.3f}\nmeanL2 top 5% threshold\t{LT:.3f}\ncandidate windows\t{t.cand.sum()}\ncandidate regions\t{len(reg)}\ntotal length kb\t{reg.LENGTH_KB.sum():.0f}\n')
print(open(f'{R}/thresholds.txt').read()); print(reg.head(25).to_string())
print(reg.LENGTH_KB.describe())
