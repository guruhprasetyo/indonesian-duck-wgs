#!/usr/bin/env bash
# Variant consequences of the marker and candidate-region SNPs (BCFtools/csq 1.19, RefSeq GCF_047663525.1-RS_2025_03).
# 1. RefSeq GFF3 -> Ensembl-style GFF3 read by bcftools csq (scripts/refseq_gff_to_csq.py), sorted and bgzipped.
# 2. bcftools csq in local mode (-l): the inputs are sites-only VCFs, so consequences are not haplotype-aware.
# 3. BCSQ field exported as data/03_markers/<name>.bcsq.tsv (input of scripts/06_markers_and_effects.py).
#
# Usage (from 03_article2_debung/): bash local/annotate_consequences.sh
# Needs: data/ref/ref.fa (GCF_047663525.1 genomic FASTA, indexed),
#        data/annotation/GCF_047663525.1_IASCAAS_PekinDuck_T2T_genomic.gff.gz (NCBI RefSeq annotation)
set -euo pipefail
cd "$(dirname "$0")/.."
A=data/annotation; M=data/03_markers
if [[ ! -s $A/csq.gff3.gz ]]; then
  python3 scripts/refseq_gff_to_csq.py $A/GCF_047663525.1_IASCAAS_PekinDuck_T2T_genomic.gff.gz $A/csq.gff3
  (grep '^#' $A/csq.gff3; grep -v '^#' $A/csq.gff3 | LC_ALL=C sort -k1,1 -k4,4n) | bgzip > $A/csq.gff3.gz
  rm $A/csq.gff3
fi
for n in markers candidates; do
  bcftools csq -l -f data/ref/ref.fa -g $A/csq.gff3.gz $M/$n.sites.vcf.gz -Oz -o $M/$n.csq.vcf.gz 2> $M/$n.csq.log
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%BCSQ\n' $M/$n.csq.vcf.gz > $M/$n.bcsq.tsv
  echo "$n: $(wc -l < $M/$n.bcsq.tsv) SNPs annotated"
done
