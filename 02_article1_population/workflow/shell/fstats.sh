# Stage fstats: formal admixture tests on the TreeMix allele-count file (LD-pruned autosomal SNPs),
# block jackknife over BLOCK_SIZE SNPs (Patterson et al. 2012; threepop/fourpop from TreeMix 1.13,
# as used by Jiang et al. 2021 Genet Sel Evol 53:35). All population combinations are computed, so
# every Indonesian group is tested both as recipient and as donor.
need "$THREEPOP"; need "$FOURPOP"
TM_INPUT="$RUN_DIR/06_treemix/treemix_input.gz"
[[ -s "$TM_INPUT" ]] || TM_INPUT="$INPUT_RUN/06_treemix/treemix_input.gz"
require_file "$TM_INPUT"
outgroup=${FSTAT_OUTGROUP:-$ROOT}
[[ -n "$outgroup" ]] || { echo "Set FSTAT_OUTGROUP (or ROOT) for the f4 tests." >&2; exit 1; }
out="$RUN_DIR/06b_fstats"; mkdir "$out"
echo "f-statistics input: $TM_INPUT ; outgroup: $outgroup"
"$THREEPOP" -i "$TM_INPUT" -k "$BLOCK_SIZE" > "$out/threepop.txt" 2> "$out/threepop.log"
"$FOURPOP"  -i "$TM_INPUT" -k "$BLOCK_SIZE" > "$out/fourpop.txt"  2> "$out/fourpop.log"
"$PYTHON" "$SCRIPT_DIR/python/fstats_summary.py" --f3 "$out/threepop.txt" --f4 "$out/fourpop.txt" \
    --outgroup "$outgroup" --indonesia "$INDONESIA_GROUPS" --z "$FSTAT_Z" --out "$out"
echo "Admixed targets (f3, Z <= -$FSTAT_Z):"; awk -F'\t' 'NR==1 || $7=="yes"' "$out/f3_all.tsv" | head -25
