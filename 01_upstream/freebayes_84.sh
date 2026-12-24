#!/usr/bin/env bash
# =====================================================================
# Joint variant calling of 84 birds (56 public BAMs + 28 Indonesian BAMs).
# FreeBayes parameters are identical to rule var_calling_freebayes in the Snakefile of the
# population_variant_calling workflow (R. Rinaldi; https://github.com/rinaldi-rpy/population_variant_calling).
# Run after the Snakemake mapping of the public samples has finished.
# DB1 (9.0x) and MD3 (10.6x) are randomly downsampled to about 5x (as the other 26 Indonesian birds) with
# samtools view -s SEED.FRACTION so that heterozygosity is not biased by depth. Original BAMs are not changed.
# Paths below are the defaults used on our server; override them with environment variables.
# =====================================================================
set -euo pipefail

REPO=${REPO:-/path/to/work/population_variant_calling}
REF=${REF:-/path/to/work/PekinDuck_T2T/GCF_047663525.1_IASCAAS_PekinDuck_T2T_genomic.fna}
OLD_BAM=${OLD_BAM:-$REPO/results_analysis/processed_reads}                       # 28 Indonesian birds
NEW_BAM=${NEW_BAM:-/path/to/work/DUCK_ASIA_WGS/04_variant_calling/processed_reads}   # 56 public samples
OUT=${OUT:-/path/to/work/DUCK_ASIA_WGS/04_variant_calling/results/variant_calling}
DS_DIR=${DS_DIR:-/path/to/work/DUCK_ASIA_WGS/04_variant_calling/downsampled}
DOWNSAMPLE=${DOWNSAMPLE:-"DB1:0.55 MD3:0.47"}   # sample:fraction (5/9.0 and 5/10.6; Qualimap depth)
DS_SEED=${DS_SEED:-42}
PREFIX=DUCK_ASIA_84
NCPU=${NCPU:-24}          # e.g. NCPU=16 bash freebayes_84.sh

mkdir -p "$OUT"; cd "$OUT"
for t in freebayes parallel vcffilter vcffirstheader vcfstreamsort vcfuniq samtools bgzip tabix; do
  command -v $t >/dev/null || { echo "Not found: $t (activate the workflow environment first)"; exit 1; }
done

# --- 0. downsample DB1 and MD3 (once; skipped if already done) ------
mkdir -p "$DS_DIR"; : > "$DS_DIR/downsample_report.tsv"
printf 'sample\tfraction\tseed\treads_original\treads_downsampled\tratio\n' >> "$DS_DIR/downsample_report.tsv"
ds_names=()
for item in $DOWNSAMPLE; do
  s=${item%%:*}; f=${item#*:}; ds_names+=("$s")
  in="$OLD_BAM/$s.sorted.bam"; out="$DS_DIR/$s.ds5x.sorted.bam"
  [[ -s "$in" ]] || { echo "Original BAM not found: $in"; exit 1; }
  if [[ ! -s "$out.bai" ]]; then
    echo "Downsampling $s fraction $f (seed $DS_SEED) ..."
    samtools view -@ 4 -b -s "${DS_SEED}${f#0}" -o "$out.tmp" "$in" && mv "$out.tmp" "$out"
    samtools index "$out"
  fi
  a=$(samtools idxstats "$in" | awk '{s+=$3} END{print s}'); b=$(samtools idxstats "$out" | awk '{s+=$3} END{print s}')
  printf '%s\t%s\t%s\t%s\t%s\t%.3f\n' "$s" "$f" "$DS_SEED" "$a" "$b" "$(awk -v a="$a" -v b="$b" 'BEGIN{print b/a}')" \
    >> "$DS_DIR/downsample_report.tsv"
done
cat "$DS_DIR/downsample_report.tsv"

# --- 1. BAM list and completeness check ----------------------------------
{ for b in "$OLD_BAM"/*.sorted.bam; do
    s=$(basename "$b" .sorted.bam); skip=0
    for d in "${ds_names[@]}"; do [[ "$s" == "$d" ]] && skip=1; done
    (( skip )) && echo "$DS_DIR/$s.ds5x.sorted.bam" || echo "$b"
  done
  ls "$NEW_BAM"/*.sorted.bam; } > bam_list_84.txt
echo "Downsampled BAMs used:"; grep ds5x bam_list_84.txt
n=$(wc -l < bam_list_84.txt); echo "Number of BAMs: $n"
[[ $n -eq 84 ]] || { echo "Expected 84 BAMs - check the folders"; exit 1; }
while read -r b; do [[ -s "$b.bai" ]] || { echo "Missing index: $b.bai"; exit 1; }; done < bam_list_84.txt

# --- 2. unique sample names (SM) ------------------------------------------
while read -r b; do samtools view -H "$b" | grep -m1 '^@RG' | tr '\t' '\n' | grep '^SM:' | cut -c4-; done \
  < bam_list_84.txt > samples_84.txt
[[ $(sort -u samples_84.txt | wc -l) -eq 84 ]] || { echo "SM sample names are not unique"; sort samples_84.txt | uniq -d; exit 1; }

# --- 3. all BAMs mapped to the same reference ----------------------------
cut -f1,2 "$REF.fai" | sort > ref_sq.txt
while read -r b; do
  samtools view -H "$b" | awk -F'\t' '$1=="@SQ"{sub("SN:","",$2);sub("LN:","",$3);print $2"\t"$3}' | sort \
    | cmp -s - ref_sq.txt || { echo "@SQ header does not match the reference: $b"; exit 1; }
done < bam_list_84.txt
echo "Checks OK: 84 BAMs, indexed, unique SM, same reference."

# --- 4. parallel FreeBayes (same parameters as the Snakefile) -------------
"$REPO/scripts/freebayes-parallel.sh" <("$REPO/scripts/fasta_generate_regions.py" "$REF.fai" 100000) "$NCPU" \
  -f "$REF" -L bam_list_84.txt \
  --use-best-n-alleles 4 --min-base-quality 10 --min-alternate-fraction 0.2 \
  --haplotype-length 0 --ploidy 2 --min-alternate-count 2 \
| vcffilter -f 'QUAL > 20' | bgzip -c > "$PREFIX.vcf.gz"
tabix -p vcf "$PREFIX.vcf.gz"

echo "Done: $OUT/$PREFIX.vcf.gz"
echo "Samples in VCF: $(zcat "$PREFIX.vcf.gz" | head -5000 | grep -m1 '^#CHROM' | cut -f10- | wc -w)"
