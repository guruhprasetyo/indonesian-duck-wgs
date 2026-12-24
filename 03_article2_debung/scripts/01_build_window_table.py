"""Debung scan: merge windowed FST (Debung vs 15 groups) and pi (16 groups) into one table.
Window filter: >= 50 SNPs in the FST window. Missing pi window = 0 (no variable site in that group). Negative FST set to 0. ZFST per comparison.
Output: results/windows_debung.tsv.gz"""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import pandas as pd, numpy as np, glob, os
D=f'{BASE}/data/01_fst_pi_scan'; OUT=f'{BASE}/results'
MINSNP=50
auto=pd.read_csv(f'{BASE}/config/autosomes.tsv',sep='\t',comment='#',header=None,names=['CHROM','CHR'])
key=['CHROM','BIN_START','BIN_END']
pi={os.path.basename(f).split('.')[0]:pd.read_csv(f,sep='\t').set_index(key)['PI'] for f in glob.glob(f'{D}/pi/*.windowed.pi')}
pops=sorted(p for p in pi if p!='DEBUNG')
tab=None
for p in pops:
    d=pd.read_csv(f'{D}/fst/DEBUNG_vs_{p}.windowed.weir.fst',sep='\t').set_index(key)
    d=d[d.N_VARIANTS>=MINSNP]
    fst=d.WEIGHTED_FST.clip(lower=0)
    z=(fst-fst.mean())/fst.std()
    t=pd.DataFrame({f'FST_{p}':fst,f'Z_{p}':z,f'NSNP_{p}':d.N_VARIANTS})
    tab=t if tab is None else tab.join(t,how='outer')
# vcftools --window-pi omits windows with no site variable within the kept birds: such windows have pi = 0.
# Pseudocount EPS (smallest non-zero pi of any group) keeps log2 ratios finite when pi = 0.
EPS=min(v[v>0].min() for v in pi.values())
tab['PI_DEBUNG']=pi['DEBUNG'].reindex(tab.index).fillna(0)
for p in pops:
    tab[f'PI_{p}']=pi[p].reindex(tab.index).fillna(0)
    tab[f'L2PIR_{p}']=np.log2((tab[f'PI_{p}']+EPS)/(tab['PI_DEBUNG']+EPS))
print('pseudocount EPS',EPS,'| windows with pi_Debung = 0:',(tab.PI_DEBUNG==0).sum())
tab=tab.reset_index().merge(auto,on='CHROM',how='inner')
tab['MID']=(tab.BIN_START+tab.BIN_END)//2
tab=tab.sort_values(['CHR','BIN_START'])
tab.to_csv(f'{OUT}/windows_debung.tsv.gz',sep='\t',index=False,float_format='%.5g')
print(len(tab),'windows; pops:',pops)
