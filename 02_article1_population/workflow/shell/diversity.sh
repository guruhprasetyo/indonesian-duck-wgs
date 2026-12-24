# Stage diversity: observed heterozygosity per sample, HO/HE/FIS per population, nucleotide
# diversity (pi) in sliding windows. Uses autosomal SNPs after QUAL + genotype-DP masking and the
# sitefilter mask, with call rate >= MISS but WITHOUT a MAF filter (rare variants are kept).
# pi is computed from variant sites only: compare populations, do not report as absolute pi.
need "$BCFTOOLS"; need "$VCFTOOLS"
[[ -e "$SITE_MASK" ]] || { echo "Missing site mask: $SITE_MASK (run STEPS=sitefilter first)" >&2; exit 1; }
DIV_SRC="$QC_DIR/02.depth.vcf.gz"; [[ -s "$DIV_SRC" ]] || DIV_SRC="$QC_DIR/02.qual.vcf.gz"
require_file "$DIV_SRC"
out="$RUN_DIR/07_diversity"; mkdir "$out"
awk '!/^#/ && NF==2 {print $1}' "$AUTOSOME_MAP" > "$out/chromosomes.txt"
chromosomes=$(paste -sd, "$out/chromosomes.txt")
max_missing=$("$PYTHON" -c "import os; print(round(1-float(os.environ['MISS']), 6))")
mask_filter=(cat)
[[ -s "$SITE_MASK" ]] && mask_filter=("$BCFTOOLS" view -T ^"$SITE_MASK" -Ou -)
sample_filter=(cat)
if [[ -n "${EXCLUDE_SAMPLES:-}" && -s "$EXCLUDE_SAMPLES" ]]; then
    sample_filter=("$BCFTOOLS" view -S ^"$EXCLUDE_SAMPLES" --force-samples -Ou -)
    echo "Diversity: excluding $(wc -l < "$EXCLUDE_SAMPLES") related sample(s)."
fi
"$BCFTOOLS" view -t "$chromosomes" "$DIV_SRC" -Ou | "${mask_filter[@]}" | "${sample_filter[@]}" | \
    "$BCFTOOLS" view -i "F_MISSING<=${max_missing}" -c 1:minor -Oz -o "$out/diversity.vcf.gz"
"$BCFTOOLS" index -t "$out/diversity.vcf.gz"
"$BCFTOOLS" query -l "$out/diversity.vcf.gz" > "$out/samples.txt"
{ printf '#SAMPLES\t%s\n' "$(paste -sd $'\t' "$out/samples.txt")"
  "$BCFTOOLS" query -f '%CHROM\t%POS[\t%GT:%DP]\n' "$out/diversity.vcf.gz"; } | \
    "$PYTHON" "$SCRIPT_DIR/python/diversity_summary.py" gt --meta "$META" --group "$GROUP_COLUMN" --out "$out"
"$PYTHON" "$SCRIPT_DIR/python/metadata.py" populations --meta "$META" --group "$GROUP_COLUMN" \
    --samples "$out/samples.txt" --out "$out/pop"
mkdir "$out/pi"
for popfile in "$out"/pop/*.txt; do
    pop=$(basename "$popfile" .txt)
    "$VCFTOOLS" --gzvcf "$out/diversity.vcf.gz" --keep "$popfile" \
        --window-pi "$PI_WINDOW" --window-pi-step "$PI_STEP" --out "$out/pi/$pop" 2> "$out/pi/$pop.vcftools.log"
done
"$PYTHON" "$SCRIPT_DIR/python/diversity_summary.py" pi --out "$out" "$out"/pi/*.windowed.pi
echo "Diversity results:"; cat "$out/population_heterozygosity.tsv" "$out/population_pi.tsv"
