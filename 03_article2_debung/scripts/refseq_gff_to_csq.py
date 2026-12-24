"""Convert NCBI RefSeq GFF3 (GCF_047663525.1) to the Ensembl-style GFF3 that bcftools csq expects:
gene ID=gene:<id>;biotype=..; transcript ID=transcript:<id>;Parent=gene:<id>;biotype=..; exon/CDS/UTR Parent=transcript:<id>."""

import os
BASE = os.environ.get('DEBUNG_BASE', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.makedirs(os.path.join(BASE, 'results', 'figures'), exist_ok=True)
import gzip, sys
src,out=sys.argv[1],sys.argv[2]
genes={}; tx={}; rows=[]
def attrs(s): return dict(kv.split('=',1) for kv in s.split(';') if '=' in kv)
with gzip.open(src,'rt') as f:
    for l in f:
        if l.startswith('#'): continue
        c=l.rstrip('\n').split('\t')
        if len(c)<9: continue
        a=attrs(c[8]); typ=c[2]
        if typ=='gene':
            genes[a['ID']]=a.get('gene_biotype','other')
            rows.append((c,'gene',a))
        elif typ in ('mRNA','lnc_RNA','transcript','ncRNA','snRNA','snoRNA','rRNA','tRNA','miRNA','primary_transcript'):
            p=a.get('Parent','')
            if p in genes:
                tx[a['ID']]='protein_coding' if typ=='mRNA' else genes[p]
                rows.append((c,'tx',a))
        elif typ in ('exon','CDS'):
            rows.append((c,'sub',a))
n={'gene':0,'tx':0,'sub':0}
with open(out,'w') as o:
    o.write('##gff-version 3\n')
    for c,k,a in rows:
        if k=='gene':
            at=f"ID=gene:{a['ID']};Name={a.get('Name',a['ID'])};biotype={a.get('gene_biotype','other')}"; t='gene'
        elif k=='tx':
            at=f"ID=transcript:{a['ID']};Parent=gene:{a['Parent']};Name={a.get('Name',a['ID'])};biotype={tx[a['ID']]}"; t='transcript'
        else:
            ps=[p for p in a.get('Parent','').split(',') if p in tx]
            if not ps: continue
            at=f"Parent={','.join('transcript:'+p for p in ps)}"; t=c[2]
        n[k]+=1
        o.write('\t'.join(c[:2]+[t]+c[3:8]+[at])+'\n')
print(n)
