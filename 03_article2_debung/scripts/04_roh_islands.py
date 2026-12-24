"""Debung ROH islands and overlap with FST/pi candidate regions.
ROH: article BCFtools/RoH segments (>=500 kb, >=50 SNPs; roh_all.hom). Genome binned in 10 kb.
ROH incidence per bin = share of birds of a population whose ROH covers the bin centre.
Debung ROH island = run of bins where >= 4 of 5 Debung birds are in ROH (80%), length >= 100 kb.
Specificity: mean incidence of the same bins in Patemon and in all other 77 birds."""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import pandas as pd, numpy as np, gzip, re
B=BASE; R=f'{B}/results'; BIN=10000
auto=pd.read_csv(f'{BASE}/config/autosomes.tsv',sep='\t',comment='#',header=None,names=['CHROM','CHR'])
L={}
with gzip.open(f'{B}/data/annotation/GCF_047663525.1_IASCAAS_PekinDuck_T2T_genomic.gff.gz','rt') as f:
    for l in f:
        if not l.startswith('##sequence-region'): continue
        m=re.match(r'##sequence-region (\S+) 1 (\d+)',l)
        if m: L[m.group(1)]=int(m.group(2))
auto['LEN']=auto.CHROM.map(L); assert auto.LEN.notna().all(); auto['LEN']=auto.LEN.astype(int)
roh=pd.read_csv(f'{B}/data/02_roh/roh_all.hom',sep=r'\s+')
pop={}
import glob,os
for fn in glob.glob(f'{B}/data/01_fst_pi_scan/pop/*.txt'):
    for s in open(fn).read().split(): pop[s]=os.path.basename(fn)[:-4]
roh['POP']=roh.IID.map(pop); assert roh.POP.notna().all()
n_pop=pd.Series(pop).value_counts()
rows=[]
for c in auto.itertuples():
    nb=c.LEN//BIN+1; centre=np.arange(nb)*BIN+BIN//2
    cov={}
    for (p,iid),g in roh[roh.CHR==c.CHROM].groupby(['POP','IID']):
        m=np.zeros(nb,bool)
        for s,e in zip(g.POS1,g.POS2): m[(centre>=s)&(centre<=e)]=True
        cov.setdefault(p,np.zeros(nb,int)); cov[p]+=m
    d=pd.DataFrame({'CHROM':c.CHROM,'CHR':c.CHR,'START':np.arange(nb)*BIN+1,'END':np.arange(nb)*BIN+BIN})
    d['DEBUNG']=cov.get('DEBUNG',np.zeros(nb,int))/n_pop['DEBUNG']
    d['PATEMON']=cov.get('PATEMON',np.zeros(nb,int))/n_pop['PATEMON']
    other=sum(v for p,v in cov.items() if p!='DEBUNG') if len(cov) else np.zeros(nb)
    d['OTHERS77']=np.asarray(other)/(n_pop.sum()-n_pop['DEBUNG'])
    rows.append(d)
bins=pd.concat(rows,ignore_index=True)
bins.to_csv(f'{R}/roh_incidence_10kb.tsv.gz',sep='\t',index=False,float_format='%.3g')
thr=0.8
isl=[]
for (chrom,ch),g in bins.groupby(['CHROM','CHR'],sort=False):
    on=(g.DEBUNG>=thr).values; idx=np.flatnonzero(np.diff(np.r_[0,on.astype(int),0]))
    for a,b in zip(idx[::2],idx[1::2]):
        s=g.iloc[a:b]
        if (b-a)*BIN>=100000:
            isl.append(dict(CHROM=chrom,CHR=ch,START=s.START.iloc[0],END=s.END.iloc[-1],LENGTH_KB=(b-a)*BIN/1000,
                MAX_DEBUNG=s.DEBUNG.max(),SHARE_5of5=(s.DEBUNG==1).mean(),MEAN_PATEMON=s.PATEMON.mean(),MEAN_OTHERS77=s.OTHERS77.mean()))
isl=pd.DataFrame(isl).sort_values(['CHR','START']).reset_index(drop=True)
isl.insert(0,'ISLAND',[f'DB_ROHI_{i+1:03d}' for i in range(len(isl))])
# overlap with candidate regions
reg=pd.read_csv(f'{R}/candidate_regions_annotated.tsv',sep='\t')
def ov(r):
    o=isl[(isl.CHROM==r.CHROM)&(isl.END>=r.START)&(isl.START<=r.END)]
    return ', '.join(o.ISLAND)
reg['ROH_ISLAND']=[ov(r) for r in reg.itertuples()]
def mean_inc(r,col):
    s=bins[(bins.CHROM==r.CHROM)&(bins.END>=r.START)&(bins.START<=r.END)]; return s[col].mean()
for col in ['DEBUNG','PATEMON','OTHERS77']: reg[f'ROH_INC_{col}']=[mean_inc(r,col) for r in reg.itertuples()]
reg.to_csv(f'{R}/candidate_regions_annotated.tsv',sep='\t',index=False,float_format='%.4g')
isl['CANDIDATES']=[', '.join(reg[(reg.CHROM==i.CHROM)&(reg.END>=i.START)&(reg.START<=i.END)].REGION) for i in isl.itertuples()]
isl.to_csv(f'{R}/debung_roh_islands.tsv',sep='\t',index=False,float_format='%.3g')
gl=auto.LEN.sum()
print('genome bins',len(bins),'| share of genome with Debung incidence>=0.8: %.3f, =1: %.3f'%((bins.DEBUNG>=.8).mean(),(bins.DEBUNG==1).mean()))
print('islands',len(isl),'total Mb %.1f'%(isl.LENGTH_KB.sum()/1000))
print('candidates overlapping an island: %d of %d'%((reg.ROH_ISLAND!='').sum(),len(reg)))
print('mean Debung ROH incidence in candidates %.2f vs genome %.2f'%(reg.ROH_INC_DEBUNG.mean(),bins.DEBUNG.mean()))
print(isl.sort_values('LENGTH_KB',ascending=False).head(15).to_string())
print(reg[['REGION','CHR','START','END','ROH_ISLAND','ROH_INC_DEBUNG','ROH_INC_PATEMON','ROH_INC_OTHERS77']].head(15).to_string())
