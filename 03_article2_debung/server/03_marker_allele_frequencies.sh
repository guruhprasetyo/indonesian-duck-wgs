#!/usr/bin/env bash
# Step 3 (server): Debung-specific SNPs (candidate markers) and all SNPs in the 97 candidate regions, with allele
# frequencies of the 16 groups from called genotypes, plus sites-only VCFs for variant-consequence annotation.
#  A. markers: |AF_Debung - AF_other 77 birds| >= 0.8; Debung >= 8 called alleles (4 of 5 birds), others >= 108 (70%)
#  B. all SNPs in the candidate regions (config/candidate_regions_debung.bed, from 02_candidate_regions.py)
#  C. sites-only VCFs of A and B (input of ../local/annotate_consequences.sh)
# Output: $OUT/03_markers/{markers_af.tsv, candidates_af.tsv, markers.sites.vcf.gz, candidates.sites.vcf.gz, grp16.txt}
#
# Usage:  VCF=/path/autosomal.vcf.gz bash 03_marker_allele_frequencies.sh
# Optional: OUT (default ./data), J=8 (chromosomes in parallel)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
VCF=${VCF:?set VCF}
OUT=${OUT:-$PWD/data}; POP=$OUT/01_fst_pi_scan/pop; O=$OUT/03_markers; J=${J:-8}
AUTO=$HERE/../config/autosomes.tsv; BED=$HERE/../config/candidate_regions_debung.bed
mkdir -p $O/chr; cd $O
[[ -s $POP/DEBUNG.txt ]] || { echo "Group lists not found: $POP (run 01_fst_pi_scan.sh first)"; exit 1; }
for f in $POP/*.txt; do p=$(basename $f .txt); awk -v p=$p '{print $1"\t"p}' $f; done > grp16.txt
bcftools query -l $VCF > samples.txt
echo "Samples in group lists: $(wc -l < grp16.txt) (expected 82); Debung: $(grep -c DEBUNG grp16.txt) (expected 5); in VCF: $(wc -l < samples.txt)"
cp $HERE/group_af.awk group_af.awk; cp $BED candidates.bed
echo "Candidate regions: $(wc -l < candidates.bed) (expected 97)"
awk '!/^#/ && NF==2 {print $1}' $AUTO > chromosomes.txt
export VCF O
one(){ c=$1
  bcftools query -r "$c" -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "$VCF" 2> $O/chr/$c.err \
   | awk -v GRP=$O/grp16.txt -v SAMPLES=$O/samples.txt -v MODE=markers -f $O/group_af.awk > $O/chr/$c.tsv; }
export -f one
echo "== $(date +%H:%M) A. Debung-specific SNPs, $(wc -l < chromosomes.txt) chromosomes"
xargs -a chromosomes.txt -P $J -I{} bash -c 'one {}'
if grep -il "error\|fail\|could not" chr/*.err; then echo "Some chromosomes failed (see the .err files above)"; exit 1; fi
{ head -1 chr/$(head -1 chromosomes.txt).tsv; for c in $(cat chromosomes.txt); do tail -n +2 chr/$c.tsv; done; } > markers_af.tsv
echo "   Debung-specific SNPs: $(( $(wc -l < markers_af.tsv) - 1 ))"
echo "== $(date +%H:%M) B. SNPs in candidate regions"
bcftools query -R candidates.bed -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' $VCF \
 | awk -v GRP=grp16.txt -v SAMPLES=samples.txt -v MODE=all -f group_af.awk > candidates_af.tsv
echo "   SNPs in candidate regions: $(( $(wc -l < candidates_af.tsv) - 1 ))"
echo "== $(date +%H:%M) C. sites-only VCFs"
tail -n +2 markers_af.tsv | cut -f1,2 > markers.pos
bcftools view -G -R markers.pos $VCF -Oz -o markers.sites.vcf.gz
bcftools view -G -R candidates.bed $VCF -Oz -o candidates.sites.vcf.gz
echo "DONE $(date +%H:%M)"
