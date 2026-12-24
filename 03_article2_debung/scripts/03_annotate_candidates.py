"""Genes overlapping Debung candidate regions (NCBI RefSeq annotation GCF_047663525.1-RS_2025_03).
A gene is assigned to a region if its span overlaps the region (no flanking extension).
Outputs: results/candidate_genes.tsv, results/candidate_regions_annotated.tsv and gene lists for enrichment (query and background)."""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import pandas as pd, gzip, re, urllib.parse as up
R=f'{BASE}/results'; G=f'{BASE}/data/annotation/GCF_047663525.1_IASCAAS_PekinDuck_T2T_genomic.gff.gz'
rows=[]
with gzip.open(G,'rt') as f:
    for l in f:
        if l.startswith('#'): continue
        c=l.rstrip('\n').split('\t')
        if c[2] not in ('gene','pseudogene'): continue
        a=dict(kv.split('=',1) for kv in c[8].split(';') if '=' in kv)
        rows.append(dict(CHROM=c[0],GSTART=int(c[3]),GEND=int(c[4]),STRAND=c[6],GENE=a.get('Name',''),
            BIOTYPE=a.get('gene_biotype',c[2]),DESCRIPTION=up.unquote(a.get('description','')),
            GENEID=re.search(r'GeneID:(\d+)',a.get('Dbxref','')).group(1) if 'GeneID:' in a.get('Dbxref','') else ''))
genes=pd.DataFrame(rows); print('genes in GFF',len(genes))
reg=pd.read_csv(f'{R}/candidate_regions.tsv',sep='\t')
out=[]
for r in reg.itertuples():
    g=genes[(genes.CHROM==r.CHROM)&(genes.GEND>=r.START)&(genes.GSTART<=r.END)].copy()
    for x in g.itertuples():
        out.append(dict(REGION=r.REGION,CHR=r.CHR,REGION_START=r.START,REGION_END=r.END,PEAK_MEANZ=r.PEAK_MEANZ,
            GENE=x.GENE,GENEID=x.GENEID,BIOTYPE=x.BIOTYPE,GSTART=x.GSTART,GEND=x.GEND,STRAND=x.STRAND,
            CONTAINS_PEAK=x.GSTART<=r.PEAK_POS<=x.GEND,DESCRIPTION=x.DESCRIPTION))
cg=pd.DataFrame(out); cg.to_csv(f'{R}/candidate_genes.tsv',sep='\t',index=False)
pc=cg[cg.BIOTYPE=='protein_coding']
named=pc[~pc.GENE.str.startswith('LOC')]
summ=cg.groupby('REGION').agg(N_GENES=('GENE','size'),N_PROTEIN_CODING=('BIOTYPE',lambda s:(s=='protein_coding').sum()),
     NAMED_PROTEIN_CODING=('GENE',lambda s:', '.join(sorted(set(g for g,b in zip(s,cg.loc[s.index,'BIOTYPE']) if b=='protein_coding' and not g.startswith('LOC'))))))
reg2=reg.merge(summ,left_on='REGION',right_index=True,how='left').fillna({'N_GENES':0,'N_PROTEIN_CODING':0,'NAMED_PROTEIN_CODING':''})
reg2.to_csv(f'{R}/candidate_regions_annotated.tsv',sep='\t',index=False,float_format='%.4g')
open(f'{R}/genes_named_protein_coding.txt','w').write('\n'.join(sorted(set(named.GENE)))+'\n')
open(f'{R}/geneids_protein_coding.txt','w').write('\n'.join(sorted(set(pc.GENEID)))+'\n')
bg=genes[(genes.BIOTYPE=='protein_coding')]
open(f'{R}/background_named_protein_coding.txt','w').write('\n'.join(sorted(set(bg.GENE[~bg.GENE.str.startswith('LOC')])))+'\n')
print('genes overlapping:',len(cg),'protein-coding:',len(pc),'named PC:',named.GENE.nunique(),'regions with no gene:',(reg2.N_GENES==0).sum())
print(reg2[['REGION','CHR','START','END','N_GENES','N_PROTEIN_CODING','NAMED_PROTEIN_CODING']].head(25).to_string())
