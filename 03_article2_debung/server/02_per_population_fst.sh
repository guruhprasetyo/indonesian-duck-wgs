#!/usr/bin/env bash
# Step 2 (server): windowed FST for the per-population scans. Each other Indonesian population (Patemon, Alabio,
# Cihateup, Mojosari, PMP Agrinak) is the focal population and is compared with the other 15 groups.
# Same VCF, groups and windows as 01_fst_pi_scan.sh; pi is not recomputed (taken from 01_fst_pi_scan/pi).
# Symmetric pairs are computed once; files already computed in step 1 or article 1 are reused when windows match.
# Output: $OUT/04_control_scan/fst/<FOCAL>_vs_<GROUP>.windowed.weir.fst (>= 75 files), summary.tsv
#
# Usage:  VCF=/path/autosomal.vcf.gz bash 02_per_population_fst.sh
# Optional: PREV=/path/05_fst (article-1 windowed FST), OUT (default ./data), J=8
set -euo pipefail
VCF=${VCF:?set VCF}; PREV=${PREV:-}
OUT=${OUT:-$PWD/data}; SCAN=$OUT/01_fst_pi_scan; O=$OUT/04_control_scan
W=50000; S=10000; J=${J:-8}
FOCAL="PATEMON ALABIO CIHATEUP MOJOSARI PMP"
command -v vcftools >/dev/null || { echo "vcftools not found"; exit 1; }
[[ -d $SCAN/pop && -d $SCAN/fst ]] || { echo "Output of 01_fst_pi_scan.sh not found in $SCAN"; exit 1; }
mkdir -p $O/fst; cd $O
POPS=$(ls $SCAN/pop/*.txt | xargs -n1 basename | sed 's/\.txt$//')
for f in $FOCAL; do [[ -s $SCAN/pop/$f.txt ]] || { echo "Missing $SCAN/pop/$f.txt"; exit 1; }; done
vcftools --version 2>&1 | head -1 > vcftools_version.txt || true
echo "Version: $(cat vcftools_version.txt)"

window_ok(){
  awk -v w=$W -v s=$S 'NR==2{c=$1;b=$2;e=$3;next} NR==3{ok=($1==c && $2-b==s && e-b+1==w); exit} END{exit !ok}' "$1"
}
rm -f FAILED reuse.txt
run(){ "$@" > /dev/null 2>&1 || echo "FAILED: $*" >> FAILED; }
throttle(){ while (( $(jobs -rp | wc -l) >= J )); do sleep 15; done; }
done_pairs=" "
echo "== $(date +%H:%M) FST focal population vs each other group"
for f in $FOCAL; do
  for p in $POPS; do
    [[ $p == $f ]] && continue
    out=fst/${f}_vs_${p}.windowed.weir.fst; [[ -s $out ]] && continue
    old=""
    for c in $SCAN/fst/${p}_vs_${f}.windowed.weir.fst $SCAN/fst/${f}_vs_${p}.windowed.weir.fst \
             ${PREV:+$PREV/${f}_vs_${p}.windowed.weir.fst} ${PREV:+$PREV/${p}_vs_${f}.windowed.weir.fst}; do
      [[ -s $c ]] && { old=$c; break; }
    done
    if [[ -n $old ]] && window_ok $old; then cp $old $out; echo "$f vs $p reused: $old" >> reuse.txt; continue; fi
    key="$(echo $f $p | tr ' ' '\n' | sort | tr '\n' '_')"         # symmetric pair: compute once
    if [[ $done_pairs == *" $key "* ]]; then continue; fi
    done_pairs="$done_pairs$key "
    throttle
    run vcftools --gzvcf $VCF --weir-fst-pop $SCAN/pop/$f.txt --weir-fst-pop $SCAN/pop/$p.txt \
        --fst-window-size $W --fst-window-step $S --out fst/${f}_vs_${p} &
  done
done
wait
[[ -s FAILED ]] && { cat FAILED; echo "See the .log files in fst/"; exit 1; }
# symmetric pairs computed once: copy to the reverse name
for f in $FOCAL; do for p in $POPS; do
  [[ $p == $f ]] && continue
  a=fst/${f}_vs_${p}.windowed.weir.fst; b=fst/${p}_vs_${f}.windowed.weir.fst
  [[ -s $a ]] || { [[ -s $b ]] && cp $b $a; }
  [[ -s $a ]] || { echo "MISSING: $a"; exit 1; }
done; done
{ echo -e "file\tn_windows"
  for x in fst/*.windowed.weir.fst; do echo -e "$(basename $x)\t$(($(wc -l < $x) - 1))"; done; } > summary.tsv
echo "FST files: $(($(wc -l < summary.tsv) - 1)) (expected >= 75)"
echo "DONE $(date +%H:%M)"
