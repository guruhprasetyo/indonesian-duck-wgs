# Changes made to the original workflow for the duck data

Original: [rinaldi-rpy/downstream_bioinformatic](https://github.com/rinaldi-rpy/downstream_bioinformatic), commit 9bbb4a1
(R. Rinaldi and C. Pita Barros; buffalo study of Nurgiartiningsih et al. 2026, Cogent Food & Agriculture 12:2762248).
`README.md` in this folder is the original documentation of that workflow.

Reference: Pekin duck T2T assembly GCF_047663525.1 (IASCAAS_PekinDuck_T2T); 39 autosomes NC_092587.1–NC_092627.1
excluding NC_092620.1 (W) and NC_092621.1 (Z); mitochondrion NC_009684.1. NC_092618.1 is chromosome 33 and
NC_092619.1 chromosome 32 (accession order differs from chromosome number).

## Files changed

1. `config/autosomes.tsv`: 24 buffalo autosomes replaced by the 39 duck autosomes (number = NCBI chromosome name).
2. `config/parameters.sh`: `CHR_SET=39`; `N_PC` 253 → 20; `ROOT` empty → `SPOTBILLED`; `MIN_DP` 5 → 2 (birds at about 5×).
3. `shell/ld.sh`, `shell/pca.sh`, `run_treemix.sh`, `run_fst_bootstrap.sh`: `--chr-set 24` → `--chr-set "$CHR_SET"`.
4. `python/remap_bim.py`: chromosome range 1–24 → 1–`CHR_SET`.
5. `python/treemix_map.py`: buffalo exclusions (NC_049568.1, NC_059181.1 and codes '25', '26', '27') replaced by the
   duck W, Z and mitochondrion; codes '25'–'27' removed from the exclusions because they are duck autosomes.
6. `tests/*`: test data adapted (accession NC_092587.1, `N_PC` 20).

Apart from `MIN_DP`, no filter, algorithm or scientific parameter of the original stages was changed.

## Stages added

| Stage (output folder) | Files | Method |
|---|---|---|
| sitefilter (`01b_sitefilter/`) | `shell/sitefilter.sh`, `python/site_mask.py` | remove sites with INFO/DP < 0.5× or > 1.5× the median; mask ±5 kb around SNPs with excess heterozygosity (F < −0.95 and HWE exact test P < 10^-6; Wigginton et al. 2005) |
| relatedness (`02b_relatedness/`) | `shell/relatedness.sh`, `python/relatedness.py` | KING-robust φ (`vcftools --relatedness2`) on LD-pruned SNPs; pairs with φ > 0.177 reported (`REL_FILTER=0`) |
| evaladmix (`04b_evaladmix/`) | `shell/evaladmix.sh`, `python/evaladmix_summary.py`, `r/plot_evaladmix.R` | evalAdmix (commit 1c1e882) on the best ADMIXTURE replicate per K; mean residual correlation within populations |
| fstats (`06b_fstats/`) | `shell/fstats.sh`, `python/fstats_summary.py` | TreeMix threepop/fourpop, jackknife over 500-SNP blocks; f3 Z ≤ −3, f4 \|Z\| ≥ 3 |
| diversity (`07_diversity/`) | `shell/diversity.sh`, `python/diversity_summary.py` | SNPs after QUAL, genotype-depth and site filters, call rate ≥ 0.90, no MAF filter; per-bird heterozygosity, H_O, unbiased H_E = 2n/(2n − 1) × 2pq (Nei 1978), F_IS; pi in 50 kb windows, 25 kb step |
| roh (`08_roh/`) | `shell/roh.sh`, `python/roh_summary.py` | Beagle 4.1 + PLINK `--homozyg` (not used in the article; see `roh_bcftools.sh`) |

## Scripts added for the article

- `roh_bcftools.sh`: BCFtools/RoH on genotype likelihoods (FreeBayes GL converted to PL; biallelic SNPs, MAF ≥ 0.01),
  allele frequencies from all 82 birds (main) and within each population (sensitivity); segments ≥ 500 kb and
  ≥ 50 SNPs; summaries with `python/roh_summary.py` (F_ROH, length classes).
- `fst_allchr.sh`: genome-wide FST and block bootstrap (2,000 replicates, 1 Mb blocks) on all 39 autosomes with
  `run_fst_bootstrap.sh`.
- `evaladmix_bestLL.sh`: evalAdmix on the ADMIXTURE replicate with the highest log-likelihood per K (the replicate
  shown in Figure 3), instead of the lowest-CV replicate used by the `evaladmix` stage.
- `fast_fstats.py`: Python reimplementation of TreeMix `threepop`/`fourpop` (same estimators, f3 bias correction and
  block jackknife; relative difference from TreeMix < 10^-5), used to compute all f3 and f4 combinations.

The Python unit tests (`python3 -m pytest tests`) pass (28 tests). The R plot test runs with `Rscript tests/test_plots.R`.
