#!/usr/bin/env bash
# Genome-wide pairwise FST and shared-block bootstrap (2,000 replicates of 1 Mb blocks) on all 39 autosomes,
# from the VCF of the relatedness stage (82 birds, MAF/call-rate filtered, before LD pruning).
# Usage: VCF=runs/<run>/02b_relatedness/autosomal.unrelated.vcf.gz META=/path/metadata.csv bash fst_allchr.sh
set -euo pipefail
D=$(cd "$(dirname "$0")" && pwd)
VCF=${VCF:?set VCF}
META=${META:?set META to the metadata CSV of the 82 birds}
W=${OUT:-$D/runs/fst_allchr}; mkdir -p $W
echo "== 1. VCF -> PLINK (all chromosomes) $(date +%H:%M)"
plink --vcf $VCF --double-id --vcf-half-call missing --allow-extra-chr --chr-set 39 no-xy \
  --biallelic-only strict --snps-only just-acgt --keep-allele-order --make-bed \
  --threads 8 --memory 16000 --out $W/qc_all
echo "== 2. chromosome check"
cut -f1 $W/qc_all.bim | uniq -c
bad=$(awk 'NR==FNR{if(!/^#/)ok[$1]=1; next} !($1 in ok)' $D/config/autosomes.tsv <(cut -f1 $W/qc_all.bim | uniq) | wc -l)
[[ $bad -eq 0 ]] || { echo "STOP: chromosomes other than the autosomes found"; exit 1; }
echo "SNP total: $(wc -l < $W/qc_all.bim)"
echo "== 3. FST and block bootstrap $(date +%H:%M)"
BASE_DIR=$D BFILE=$W/qc_all VCF_PATH=$VCF META_PATH=$META OUT_DIR=$W/05_bootstrap bash $D/run_fst_bootstrap.sh
echo "== DONE $(date +%H:%M)"
