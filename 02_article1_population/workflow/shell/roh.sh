# Stage roh: Beagle 4.1 genotype-likelihood refinement/imputation per autosome (gl= mode uses the
# FreeBayes FORMAT/GL field, suited to ~5x data), keep SNPs with DR2 >= ROH_DR2 and MAF >= ROH_MAF,
# then PLINK --homozyg (after Wang et al. 2026: imputed data, window-het 1).
# Beagle 5 is not used: it reports no DR2 for genotyped markers without a reference panel.
need "$BCFTOOLS"; need "$BEAGLE"; require_plink19; require_file "$DIV_VCF"
"$BCFTOOLS" view -h "$DIV_VCF" | grep -q '^##FORMAT=<ID=GL,' || {
    echo "ROH: $DIV_VCF has no FORMAT/GL field (needed for Beagle gl= mode)." >&2; exit 1; }
out="$RUN_DIR/08_roh"; mkdir -p "$out/beagle" "$out/tmp"
awk '!/^#/ && NF==2 {print $1}' "$AUTOSOME_MAP" > "$out/chromosomes.txt"
: > "$out/beagle_parts.txt"
while read -r chrom; do
    "$BCFTOOLS" view -r "$chrom" "$DIV_VCF" -Oz -o "$out/tmp/$chrom.vcf.gz"
    "$BCFTOOLS" index -t "$out/tmp/$chrom.vcf.gz"
    n=$("$BCFTOOLS" index -n "$out/tmp/$chrom.vcf.gz")
    if (( n < 2 )); then echo "ROH: skip $chrom (<2 SNPs)"; rm -f "$out/tmp/$chrom.vcf.gz"*; continue; fi
    "$BEAGLE" -Xmx"$BEAGLE_MEM" gl="$out/tmp/$chrom.vcf.gz" out="$out/beagle/$chrom" \
        nthreads="$THREADS" seed="$SEED" > "$out/beagle/$chrom.stdout" 2>&1 || {
        echo "Beagle failed on $chrom; see $out/beagle/$chrom.log / .stdout" >&2; exit 1; }
    "$BCFTOOLS" index -t "$out/beagle/$chrom.vcf.gz"
    echo "$out/beagle/$chrom.vcf.gz" >> "$out/beagle_parts.txt"
    rm -f "$out/tmp/$chrom.vcf.gz"*
done < "$out/chromosomes.txt"
rmdir "$out/tmp" 2>/dev/null || true
"$BCFTOOLS" concat -f "$out/beagle_parts.txt" -Oz -o "$out/imputed.vcf.gz"
"$BCFTOOLS" index -t "$out/imputed.vcf.gz"
"$BCFTOOLS" view -i "INFO/DR2>=${ROH_DR2}" -q "${ROH_MAF}:minor" "$out/imputed.vcf.gz" -Ou | \
    "$BCFTOOLS" annotate --set-id '%CHROM:%POS:%REF:%ALT' -Oz -o "$out/roh_input.vcf.gz"
"$BCFTOOLS" index -t "$out/roh_input.vcf.gz"
printf 'Imputed_SNPs\t%s\nSNPs_DR2_MAF_pass\t%s\n' \
    "$("$BCFTOOLS" index -n "$out/imputed.vcf.gz")" "$("$BCFTOOLS" index -n "$out/roh_input.vcf.gz")" \
    | tee "$out/roh_snps.tsv"
(( $("$BCFTOOLS" index -n "$out/roh_input.vcf.gz") > 0 )) || {
    echo "ROH: no SNP passed DR2 >= $ROH_DR2 and MAF >= $ROH_MAF; check 08_roh/imputed.vcf.gz (INFO/DR2)." >&2; exit 1; }
"$PLINK" --vcf "$out/roh_input.vcf.gz" --double-id --allow-extra-chr --keep-allele-order \
    --threads "$THREADS" --make-bed --out "$out/roh.accessions"
"$PYTHON" "$SCRIPT_DIR/python/remap_bim.py" "$out/roh.accessions.bim" "$AUTOSOME_MAP" "$out/roh.bim"
cp "$out/roh.accessions.bed" "$out/roh.bed"; cp "$out/roh.accessions.fam" "$out/roh.fam"
"$PLINK" --bfile "$out/roh" --chr-set "$CHR_SET" no-xy --geno 0 --homozyg \
    --homozyg-kb "$ROH_KB" --homozyg-snp "$ROH_SNP" --homozyg-density "$ROH_DENSITY" --homozyg-gap "$ROH_GAP" \
    --homozyg-window-snp "$ROH_WIN_SNP" --homozyg-window-het "$ROH_WIN_HET" \
    --homozyg-window-missing "$ROH_WIN_MISS" --homozyg-window-threshold 0.05 \
    --threads "$THREADS" --out "$out/roh"
fai_arg=(); [[ -n "${REF_FAI:-}" && -s "$REF_FAI" ]] && fai_arg=(--fai "$REF_FAI")
"$PYTHON" "$SCRIPT_DIR/python/roh_summary.py" --hom "$out/roh.hom" --fam "$out/roh.fam" --meta "$META" \
    --group "$GROUP_COLUMN" --autosomes "$AUTOSOME_MAP" "${fai_arg[@]}" --vcf "$DIV_VCF" --out "$out"
rm -f "$out/roh.accessions".{bed,bim,fam}
echo "ROH results:"; cat "$out/population_roh.tsv"
