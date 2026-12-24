#!/usr/bin/env bash
# Step 1 (server): windowed Weir & Cockerham FST between Debung and each of the other 15 groups, and windowed
# nucleotide diversity (pi) of all 16 groups, in 50 kb windows with a 10 kb step (82 birds, groups as in article 1).
# Inputs are only read. Output: $OUT/01_fst_pi_scan/{pop,fst,pi,summary.tsv}
#
# Usage:
#   VCF=/path/02_ld/autosomal.vcf.gz POPDIR=/path/05_fst/pop bash 01_fst_pi_scan.sh
# Optional: PREV=/path/05_fst (windowed FST files of article 1, reused when they use the same windows),
#           OUT=/path/output (default ./data), J=8 (parallel jobs)
# VCF    = autosomal biallelic SNPs of the 82 birds after MAF/call-rate filtering, before LD pruning (article 1)
# POPDIR = one sample list per group (<GROUP>.txt), identical to the article-1 FST groups
set -euo pipefail
VCF=${VCF:?set VCF}; POPDIR=${POPDIR:?set POPDIR}; PREV=${PREV:-}
OUT=${OUT:-$PWD/data}; O=$OUT/01_fst_pi_scan
W=50000; S=10000; J=${J:-8}
command -v vcftools >/dev/null || { echo "vcftools not found"; exit 1; }
command -v bcftools >/dev/null || { echo "bcftools not found"; exit 1; }
mkdir -p $O/fst $O/pi; cd $O
[[ -d pop ]] || cp -r "$POPDIR" pop
[[ -s pop/DEBUNG.txt ]] || { echo "pop/DEBUNG.txt missing"; exit 1; }
bcftools query -l $VCF | sort > samples_vcf.txt
cat pop/*.txt | sort > samples_pop.txt
echo "Samples in VCF: $(wc -l < samples_vcf.txt); in group lists: $(wc -l < samples_pop.txt)"
comm -3 samples_vcf.txt samples_pop.txt | head
POPS=$(ls pop/*.txt | xargs -n1 basename | sed 's/\.txt$//')
echo "Groups: $(echo $POPS | tr '\n' ' ')"

window_ok(){  # existing FST file uses 50 kb windows with a 10 kb step
  awk -v w=$W -v s=$S 'NR==2{c=$1;b=$2;e=$3;next} NR==3{ok=($1==c && $2-b==s && e-b+1==w); exit} END{exit !ok}' "$1"
}
rm -f FAILED reuse.txt
run(){ "$@" > /dev/null 2>&1 || echo "FAILED: $*" >> FAILED; }
throttle(){ while (( $(jobs -rp | wc -l) >= J )); do sleep 15; done; }

echo "== $(date +%H:%M) FST Debung vs each group"
for p in $POPS; do
  [[ $p == DEBUNG ]] && continue
  out=fst/DEBUNG_vs_$p.windowed.weir.fst; [[ -s $out ]] && continue
  old=""
  if [[ -n $PREV ]]; then for c in $PREV/DEBUNG_vs_$p.windowed.weir.fst $PREV/${p}_vs_DEBUNG.windowed.weir.fst; do [[ -s $c ]] && old=$c; done; fi
  if [[ -n $old ]] && window_ok $old; then cp $old $out; echo "$p reused from article 1: $old" >> reuse.txt; continue; fi
  throttle
  run vcftools --gzvcf $VCF --weir-fst-pop pop/DEBUNG.txt --weir-fst-pop pop/$p.txt \
      --fst-window-size $W --fst-window-step $S --out fst/DEBUNG_vs_$p &
done
echo "== $(date +%H:%M) pi of each group"
for p in $POPS; do
  [[ -s pi/$p.windowed.pi ]] && continue
  throttle
  run vcftools --gzvcf $VCF --keep pop/$p.txt --window-pi $W --window-pi-step $S --out pi/$p &
done
wait
[[ -s FAILED ]] && { cat FAILED; echo "See the .log files in fst/ and pi/"; exit 1; }
{ echo -e "file\tn_windows"
  for f in fst/*.windowed.weir.fst pi/*.windowed.pi; do echo -e "$(basename $f)\t$(($(wc -l < $f) - 1))"; done; } | tee summary.tsv
[[ -s reuse.txt ]] && cat reuse.txt
echo "DONE $(date +%H:%M)"
