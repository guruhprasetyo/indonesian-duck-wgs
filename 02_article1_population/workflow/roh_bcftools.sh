#!/usr/bin/env bash
# ROH with bcftools roh (HMM on genotype likelihoods; Narasimhan et al. 2016) instead of Beagle imputation.
# Sites: biallelic SNPs, MAF >= 0.01 (all 82 birds), FreeBayes GL converted to PL.
# Main run: AF from PL of all samples; sensitivity: AF from PL within each population (samples subset first).
# ROH kept if length >= 500 kb and >= 50 SNPs (same thresholds as the PLINK plan), then roh_summary.py.
# Usage: RUN_DIR=runs/<run of run_all.sh> META=/path/metadata.csv bash roh_bcftools.sh   (optional P=6, CHRS=chr1,chr2)
set -euo pipefail
D=$(cd "$(dirname "$0")" && pwd)
R=${RUN_DIR:?set RUN_DIR to the run folder of run_all.sh (contains 07_diversity/)}
META=${META:?set META to the metadata CSV of the 82 birds}
VCF=$R/07_diversity/diversity.vcf.gz
O=$R/08_roh_bcftools; mkdir -p $O/pl $O/all $O/perpop $O/log
P=${P:-6}
if [[ -n "${CHRS:-}" ]]; then echo "$CHRS" | tr ',' '\n' > $O/chromosomes.txt
else awk '!/^#/ && NF==2 {print $1}' $D/config/autosomes.tsv > $O/chromosomes.txt; fi
echo "Chromosomes: $(wc -l < $O/chromosomes.txt)  start $(date +%H:%M)"
prep() { c=$1
  bcftools view -r "$c" -m2 -M2 -v snps -q 0.01:minor -Ou "$VCF" 2>>$O/log/$c.prep.log \
  | bcftools +tag2tag - -Ou -- --GL-to-PL 2>>$O/log/$c.prep.log \
  | bcftools view -Oz -o $O/pl/$c.vcf.gz 2>>$O/log/$c.prep.log
  bcftools index -t $O/pl/$c.vcf.gz; }
roh_all() { c=$1; bcftools roh -e PL,- -O r -o $O/all/$c.txt $O/pl/$c.vcf.gz 2>>$O/log/$c.roh.log; }
roh_pop() { c=$1   # -S together with -e PL,file segfaults in bcftools 1.24: subset the samples first
  for pf in $R/07_diversity/pop/*.txt; do p=$(basename $pf .txt); t=$O/perpop/tmp_${p}__$c.vcf.gz
    bcftools view -S $pf -Oz -o $t $O/pl/$c.vcf.gz 2>>$O/log/$c.rohpop.log
    bcftools roh -e PL,- -O r -o $O/perpop/${p}__$c.txt $t 2>>$O/log/$c.rohpop.log
    rm -f $t; done; }
export -f prep roh_all roh_pop; export O VCF R
echo "== 1. PL $(date +%H:%M)"; xargs -a $O/chromosomes.txt -P $P -I{} bash -c 'prep {}'
echo "== 2. roh all $(date +%H:%M)"; xargs -a $O/chromosomes.txt -P $P -I{} bash -c 'roh_all {}'
echo "== 3. roh perpop $(date +%H:%M)"; xargs -a $O/chromosomes.txt -P $P -I{} bash -c 'roh_pop {}'
echo "== 4. summaries $(date +%H:%M)"
awk '{print $1,$1,0,0,0,-9}' $R/07_diversity/samples.txt > $O/samples.fam
for set in all perpop; do
  { echo "FID IID CHR POS1 POS2 KB NSNP QUAL"
    cat $O/$set/*.txt | awk '$1=="RG" && $6>=500000 && $7>=50 {printf "%s %s %s %s %s %.3f %s %s\n",$2,$2,$3,$4,$5,$6/1000,$7,$8}'
  } > $O/roh_$set.hom
  mkdir -p $O/summary_$set
  python3 $D/python/roh_summary.py --hom $O/roh_$set.hom --fam $O/samples.fam --meta $META \
    --autosomes $D/config/autosomes.tsv --vcf $VCF --out $O/summary_$set
  echo "-- $set: ROH segments $(( $(wc -l < $O/roh_$set.hom) - 1 ))"; cat $O/summary_$set/population_roh.tsv
done
echo "== DONE $(date +%H:%M)"
