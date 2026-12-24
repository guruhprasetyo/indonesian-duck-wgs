# Stage relatedness: KING-robust kinship on LD-pruned autosomal SNPs (vcftools --relatedness2).
# REL_FILTER=0 (default): report only. REL_FILTER=1: drop flagged samples from all later stages.
need "$VCFTOOLS"; need "$BCFTOOLS"; require_plink19; require_file "$LD_PREFIX.bed"
out="$RUN_DIR/02b_relatedness"; mkdir "$out"
"$PLINK" --bfile "$LD_PREFIX" --chr-set "$CHR_SET" no-xy --keep-allele-order \
    --recode vcf-iid bgz --threads "$THREADS" --out "$out/pruned"
"$PLINK" --bfile "$LD_PREFIX" --chr-set "$CHR_SET" no-xy --missing --threads "$THREADS" --out "$out/pruned"
"$VCFTOOLS" --gzvcf "$out/pruned.vcf.gz" --relatedness2 --out "$out/pruned"
"$PYTHON" "$SCRIPT_DIR/python/relatedness.py" --rel "$out/pruned.relatedness2" --imiss "$out/pruned.imiss" \
    --meta "$META" --group "$GROUP_COLUMN" --max-phi "$REL_MAX_PHI" --out "$out"
rm -f "$out/pruned.vcf.gz"
if [[ "$REL_FILTER" == 1 && -s "$out/exclude_related.txt" ]]; then
    awk '{print $1, $1}' "$out/exclude_related.txt" > "$out/exclude_related.plink.txt"
    "$PLINK" --bfile "$LD_PREFIX" --chr-set "$CHR_SET" no-xy --keep-allele-order \
        --remove "$out/exclude_related.plink.txt" --make-bed --out "$out/merged.pruned.unrelated"
    "$BCFTOOLS" view -S ^"$out/exclude_related.txt" --force-samples "$AUTO_VCF" -Oz -o "$out/autosomal.unrelated.vcf.gz"
    "$BCFTOOLS" index -t "$out/autosomal.unrelated.vcf.gz"
    cp "$out/exclude_related.txt" "$out/exclude_applied.txt"
    LD_PREFIX="$out/merged.pruned.unrelated"; AUTO_VCF="$out/autosomal.unrelated.vcf.gz"
    EXCLUDE_SAMPLES="$out/exclude_applied.txt"
    echo "REL_FILTER=1: removed $(wc -l < "$out/exclude_applied.txt") related sample(s) from later stages."
else
    echo "REL_FILTER=$REL_FILTER: kinship reported only (see 02b_relatedness/kinship_pairs.tsv)."
fi
