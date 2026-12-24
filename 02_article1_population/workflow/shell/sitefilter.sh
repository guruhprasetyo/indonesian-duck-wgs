# Stage sitefilter: global-depth and excess-heterozygosity site masks (Wang et al. 2026).
# Mask is computed on autosomal SNPs after QUAL + per-genotype DP masking, BEFORE MAF/missing
# filters, then applied to the QC VCF (structure analyses) and reused by the diversity/roh stages.
need "$BCFTOOLS"; require_file "$QC_VCF"
SITE_SRC="$QC_DIR/02.depth.vcf.gz"; [[ -s "$SITE_SRC" ]] || SITE_SRC="$QC_DIR/02.qual.vcf.gz"
require_file "$SITE_SRC"
out="$RUN_DIR/01b_sitefilter"; mkdir "$out"
awk '!/^#/ && NF==2 {print $1}' "$AUTOSOME_MAP" > "$out/chromosomes.txt"
chromosomes=$(paste -sd, "$out/chromosomes.txt")
echo "Site mask source: $SITE_SRC"
median=$("$BCFTOOLS" view -t "$chromosomes" "$SITE_SRC" -Ou | "$BCFTOOLS" query -f '%INFO/DP\n' | \
    "$PYTHON" "$SCRIPT_DIR/python/site_mask.py" median)
echo "Median INFO/DP (autosomal SNPs): $median"
"$BCFTOOLS" view -t "$chromosomes" "$SITE_SRC" -Ou | "$BCFTOOLS" query -f '%CHROM\t%POS\t%INFO/DP[\t%GT]\n' | \
    "$PYTHON" "$SCRIPT_DIR/python/site_mask.py" mask --median "$median" \
        --dp-low "$DP_LOW_FACTOR" --dp-high "$DP_HIGH_FACTOR" --exhet-f "$EXHET_F" --exhet-p "$EXHET_P" \
        --exhet-pad "$EXHET_PAD" --min-called "$MIN_CALLED_EXHET" \
        --bed "$out/exclude.bed" --summary "$out/site_mask_summary.tsv"
printf 'source\t%s\n' "$SITE_SRC" >> "$out/site_mask_summary.tsv"
if [[ -s "$out/exclude.bed" ]]; then
    "$BCFTOOLS" view -T ^"$out/exclude.bed" "$QC_VCF" -Oz -o "$out/04.sitefilter.vcf.gz"
else
    "$BCFTOOLS" view "$QC_VCF" -Oz -o "$out/04.sitefilter.vcf.gz"
fi
"$BCFTOOLS" index -t "$out/04.sitefilter.vcf.gz"
n_before=$("$BCFTOOLS" index -n "$QC_VCF"); n_after=$("$BCFTOOLS" index -n "$out/04.sitefilter.vcf.gz")
printf 'qc_snps_before\t%s\nqc_snps_after\t%s\n' "$n_before" "$n_after" >> "$out/site_mask_summary.tsv"
cat "$out/site_mask_summary.tsv"
