"""Permutation test: are FST/pi candidate regions enriched in Debung ROH islands?
Each region is placed at a random position on its own chromosome (length kept), 10,000 permutations;
statistic = number of regions overlapping at least one island."""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import pandas as pd, numpy as np
R=f'{BASE}/results'
reg=pd.read_csv(f'{R}/candidate_regions_annotated.tsv',sep='\t'); isl=pd.read_csv(f'{R}/debung_roh_islands.tsv',sep='\t')
bins=pd.read_csv(f'{R}/roh_incidence_10kb.tsv.gz',sep='\t'); clen=bins.groupby('CHROM').END.max()
obs=(reg.ROH_ISLAND.fillna('')!='').sum()
rng=np.random.default_rng(20261129); N=10000; cnt=np.zeros(N,int)
I={c:(g.START.values,g.END.values) for c,g in isl.groupby('CHROM')}
for r in reg.itertuples():
    ln=r.END-r.START; s=rng.integers(1,clen[r.CHROM]-ln,N); e=s+ln
    if r.CHROM in I:
        a,b=I[r.CHROM]; hit=((e[:,None]>=a[None,:])&(s[:,None]<=b[None,:])).any(1); cnt+=hit
p=(np.sum(cnt>=obs)+1)/(N+1)
txt=f'observed regions in islands\t{obs}\nexpected (mean of permutations)\t{cnt.mean():.1f}\n95th percentile\t{np.percentile(cnt,95):.0f}\nfold enrichment\t{obs/cnt.mean():.2f}\nempirical P\t{p:.2g}\n'
open(f'{R}/roh_overlap_permutation.txt','w').write(txt); print(txt)
