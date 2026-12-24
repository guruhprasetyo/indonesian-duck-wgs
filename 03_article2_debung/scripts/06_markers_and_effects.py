"""Debung-specific variants (candidate markers) and predicted variant effects (bcftools csq, RefSeq GCF_047663525.1).
Input (server script debung_markers.sh): markers_af.tsv (|AF_Debung - AF_rest| >= 0.8; Debung >= 8 alleles called,
other 77 birds >= 108 alleles), candidates_af.tsv (all SNPs in the 97 candidate regions), *.csq.vcf.gz -> *.bcsq.tsv.
'Debung allele' = the allele more frequent in Debung. Allele frequencies come from called genotypes (about 5x depth).
Tier 1 (diagnostic): Debung allele frequency 1.0 in Debung, <= 0.05 in the other 77 birds, <= 0.10 in Patemon.
Tier 2 (near-diagnostic): >= 0.90 in Debung, <= 0.10 in the others, <= 0.20 in Patemon."""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import pandas as pd, numpy as np
D=f'{BASE}/data/03_markers'; R=f'{BASE}/results'
auto=pd.read_csv(f'{BASE}/config/autosomes.tsv',sep='\t',comment='#',header=None,names=['CHROM','CHR'])
SEV=['stop_gained','stop_lost','start_lost','frameshift','splice_acceptor','splice_donor','missense','inframe_deletion','inframe_insertion',
     'splice_region','stop_retained','synonymous','5_prime_utr','3_prime_utr','non_coding','intron','intergenic']
RANK={c:i for i,c in enumerate(SEV)}
def parse_bcsq(s):
    """most severe consequence, genes, amino-acid change of the most severe entry"""
    if s=='.' or not isinstance(s,str): return 'intergenic','',''
    best=None
    for e in s.split(','):
        if e.startswith('@'): continue
        f=e.lstrip('*').split('|'); cons=f[0].split('&')
        for c in cons:
            r=RANK.get(c,len(SEV))
            if best is None or r<best[0]: best=(r,c,f[1] if len(f)>1 else '',f[5] if len(f)>5 else '')
    genes=sorted({e.lstrip('*').split('|')[1] for e in s.split(',') if not e.startswith('@') and len(e.split('|'))>1})
    return (best[1] if best else 'intergenic'),', '.join(g for g in genes if g),(best[3] if best else '')
def load(name):
    af=pd.read_csv(f'{D}/{name}_af.tsv',sep='\t')
    cs=pd.read_csv(f'{D}/{name}.bcsq.tsv',sep='\t',header=None,names=['CHROM','POS','REF','ALT','BCSQ'])
    cs[['CONSEQUENCE','GENES','AA_CHANGE']]=pd.DataFrame([parse_bcsq(x) for x in cs.BCSQ],index=cs.index)
    d=af.merge(cs.drop(columns='BCSQ'),on=['CHROM','POS','REF','ALT'],how='left').merge(auto,on='CHROM')
    alt=d.AF_DEBUNG>=d.AF_REST
    d['DEBUNG_ALLELE']=np.where(alt,d.ALT,d.REF)
    afc=[c for c in d.columns if c.startswith('AF_')]
    for c in afc: d[c]=np.where(alt,d[c],1-d[c])     # frequency of the Debung allele in every group
    d['DELTA_AF']=d.AF_DEBUNG-d.AF_REST
    return d.sort_values(['CHR','POS'])
m=load('markers'); c=load('candidates')
reg=pd.read_csv(f'{R}/candidate_regions_annotated.tsv',sep='\t')
def in_region(d):
    out=np.array(['']*len(d),dtype=object)
    for r in reg.itertuples():
        sel=((d.CHROM==r.CHROM)&(d.POS>=r.START)&(d.POS<=r.END)).values; out[sel]=r.REGION
    return out
m['CANDIDATE_REGION']=in_region(m); c['CANDIDATE_REGION']=in_region(c)
t1=(m.AF_DEBUNG>=0.999)&(m.AF_REST<=0.05)&(m.AF_PATEMON<=0.10)
t2=(m.AF_DEBUNG>=0.90)&(m.AF_REST<=0.10)&(m.AF_PATEMON<=0.20)
m['TIER']=np.where(t1,'1 diagnostic',np.where(t2,'2 near-diagnostic','3 differentiated'))
PROT=['stop_gained','stop_lost','start_lost','frameshift','splice_acceptor','splice_donor','missense','inframe_deletion','inframe_insertion']
cols=['CHR','CHROM','POS','REF','ALT','DEBUNG_ALLELE','AF_DEBUNG','AF_PATEMON','AF_REST','DELTA_AF','AN_DEBUNG','AN_REST','CONSEQUENCE','GENES','AA_CHANGE','CANDIDATE_REGION']
grp=[x for x in m.columns if x.startswith('AF_') and x not in ('AF_DEBUNG','AF_REST','AF_PATEMON')]
mk=m[cols+grp+['TIER']]
pc=c[c.CONSEQUENCE.isin(PROT)&(c.DELTA_AF>=0.5)][cols+grp].sort_values('DELTA_AF',ascending=False)
summ=pd.DataFrame({
 'item':['SNPs |dAF| >= 0.8 (all tiers)','Tier 1 diagnostic','Tier 2 near-diagnostic','Tier 1+2 inside candidate regions',
         'Tier 1+2 protein-altering','SNPs in candidate regions','protein-altering SNPs in candidate regions with dAF >= 0.5','genes with such SNPs'],
 'value':[len(m),int(t1.sum()),int((t2&~t1).sum()),int(((t1|t2)&(m.CANDIDATE_REGION!='')).sum()),
          int(((t1|t2)&m.CONSEQUENCE.isin(PROT)).sum()),len(c),len(pc),pc.GENES.str.split(', ').explode().nunique()]})
cons=pd.concat([m.CONSEQUENCE.value_counts().rename('all_dAF>=0.8'),m[t1|t2].CONSEQUENCE.value_counts().rename('tier1+2'),
                c.CONSEQUENCE.value_counts().rename('candidate_regions')],axis=1).fillna(0).astype(int)
cons=cons.reindex([s for s in SEV if s in cons.index]+[s for s in cons.index if s not in SEV])
perchr=m[t1|t2].groupby('CHR').size().rename('tier1+2').to_frame()
mk.to_csv(f'{R}/debung_markers_all.tsv.gz',sep='\t',index=False)
pc.to_csv(f'{R}/candidate_protein_altering.tsv',sep='\t',index=False)
with pd.ExcelWriter(f'{R}/Debung_markers_and_effects.xlsx') as w:
    pd.DataFrame({'note':[__doc__.strip(),
      'Consequences: bcftools csq with the NCBI RefSeq annotation (GCF_047663525.1-RS_2025_03) converted to Ensembl-style GFF3; most severe consequence across transcripts.',
      'Protein-altering = stop gained/lost, start lost, frameshift, splice acceptor/donor, missense, in-frame indel.',
      'Caveat: genotypes from about 5x data; single-SNP frequencies (5 Debung birds) need validation (e.g. PCR-RFLP or KASP on more birds) before use as breed markers.']}).to_excel(w,sheet_name='README',index=False)
    summ.to_excel(w,sheet_name='summary',index=False)
    cons.to_excel(w,sheet_name='consequences')
    mk[mk.TIER.str.startswith(('1','2'))].to_excel(w,sheet_name='tier1_2_markers',index=False)
    mk[mk.TIER.str.startswith(('1','2'))&mk.CONSEQUENCE.isin(PROT)].to_excel(w,sheet_name='tier1_2_protein_altering',index=False)
    pc.to_excel(w,sheet_name='candidates_protein_alt',index=False)
    perchr.to_excel(w,sheet_name='tier1_2_per_chr')
print(summ.to_string(index=False)); print(cons.to_string())
print(mk[mk.TIER.str.startswith(('1','2'))&mk.CONSEQUENCE.isin(PROT)][['CHR','POS','AF_DEBUNG','AF_PATEMON','AF_REST','CONSEQUENCE','GENES','AA_CHANGE','CANDIDATE_REGION','TIER']].to_string(index=False))
print(pc[['CHR','POS','AF_DEBUNG','AF_PATEMON','AF_REST','CONSEQUENCE','GENES','AA_CHANGE','CANDIDATE_REGION']].head(30).to_string(index=False))
