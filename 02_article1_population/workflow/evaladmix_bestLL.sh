#!/usr/bin/env bash
# evalAdmix (Garcia-Erill & Albrechtsen 2020) on the ADMIXTURE replicate with the HIGHEST log-likelihood per K
# (the same replicate plotted in Fig. 3), not the lowest-CV replicate chosen by admixture_summary.py.
# Usage: RUN_DIR=runs/<run of run_all.sh> bash evaladmix_bestLL.sh      (K = 2..10, 16 threads)
#        KS="6 8" P=24 RUN_DIR=... bash evaladmix_bestLL.sh
set -euo pipefail
R=${RUN_DIR:?set RUN_DIR to the run folder of run_all.sh (contains 04_admixture/)}
A=$R/04_admixture
O=$R/04c_evaladmix_bestLL; mkdir -p $O
KS=${KS:-"2 3 4 5 6 7 8 9 10"}; P=${P:-16}
command -v evalAdmix >/dev/null || { echo "evalAdmix not found in PATH"; exit 1; }
echo -e "K\treplicate\tloglik\tCV" > $O/best_LL_per_K.tsv
for k in $KS; do
  best=""; bestll=""
  for d in $A/K${k}_rep*; do
    [[ -s $d/input.${k}.Q && -s $d/input.${k}.P ]] || { echo "K$k: $d incomplete"; exit 1; }
    ll=$(grep "^Loglikelihood:" $d/admixture.log | tail -1 | awk '{print $2}')
    if [[ -z "$bestll" ]] || awk -v a="$ll" -v b="$bestll" 'BEGIN{exit !(a>b)}'; then best=$d; bestll=$ll; fi
  done
  cv=$(grep -o "CV error (K=${k}): [0-9.]*" $best/admixture.log | awk '{print $NF}')
  echo -e "$k\t$(basename $best)\t$bestll\t$cv" >> $O/best_LL_per_K.tsv
  echo "== K=$k  $(basename $best)  LL=$bestll  $(date +%H:%M)"
  evalAdmix -plink $best/input -fname $best/input.${k}.P -qname $best/input.${k}.Q \
    -o $O/K${k}.corres.txt -P $P > $O/K${k}.log 2>&1
  cp $best/input.${k}.Q $O/K${k}.Q
done
cp $A/K2_rep1/input.fam $O/samples.fam
echo "DONE $(date +%H:%M)"; cat $O/best_LL_per_K.tsv
