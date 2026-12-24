# Stage evaladmix: goodness of fit of the best ADMIXTURE replicate per K (Garcia-Erill & Albrechtsen
# 2020, Mol Ecol Resour 20:1440). Residual correlations near 0 = good fit; positive correlation
# among members of one population = that population is poorly described at this K.
need "$EVALADMIX"
ADMIX_DIR="$RUN_DIR/04_admixture"; [[ -d "$ADMIX_DIR" ]] || ADMIX_DIR="$INPUT_RUN/04_admixture"
require_file "$ADMIX_DIR/cv_best_per_k.csv"
out="$RUN_DIR/04b_evaladmix"; mkdir "$out"
echo "evalAdmix input: $ADMIX_DIR"
while IFS=, read -r k rep cv dir; do
    [[ "$k" == K ]] && continue
    [[ -d "$dir" ]] || dir="$ADMIX_DIR/K${k}_rep${rep}"
    require_file "$dir/input.${k}.Q"; require_file "$dir/input.${k}.P"
    "$EVALADMIX" -plink "$dir/input" -fname "$dir/input.${k}.P" -qname "$dir/input.${k}.Q" \
        -o "$out/K${k}.corres.txt" -P "$THREADS" > "$out/K${k}.log" 2>&1
    require_file "$out/K${k}.corres.txt"
    cp "$dir/input.fam" "$out/samples.fam"
    echo "evalAdmix K=$k (replicate $rep, CV $cv) done"
done < "$ADMIX_DIR/cv_best_per_k.csv"
"$PYTHON" "$SCRIPT_DIR/python/evaladmix_summary.py" --dir "$out" --fam "$out/samples.fam" \
    --meta "$META" --group "$GROUP_COLUMN"
if command -v Rscript >/dev/null; then
    Rscript --vanilla "$SCRIPT_DIR/r/plot_evaladmix.R" "$out" || echo "evalAdmix plot failed; tables kept."
else
    echo "Rscript unavailable: evalAdmix plots skipped."
fi
cat "$out/evaladmix_by_population.tsv"
