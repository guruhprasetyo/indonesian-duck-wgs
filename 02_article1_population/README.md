# Article 1: population structure, gene flow and diversity

Code for *Whole-genome resequencing reveals a distinct genetic lineage, historical gene flow and conservation
priorities in Indonesian local ducks (Anas platyrhynchos)* (Prasetyo et al., submitted).

`workflow/` is the population-genomics workflow of R. Rinaldi and C. Pita Barros
([downstream_bioinformatic](https://github.com/rinaldi-rpy/downstream_bioinformatic)), adapted to the 39 duck
autosomes and extended with further stages. All changes are listed in `workflow/CHANGES_FOR_DUCKS.md`;
`workflow/README.md` is the original documentation.

## Input

The joint VCF of the 84 birds from `../01_upstream/freebayes_84.sh` and the metadata `../metadata/samples_84.csv`
(group in `Group Label`). The two Laotian samples (CRR135452, CRR135453) are removed from all analyses after variant
filtering: use the 82 rows marked `yes` in the last column as the metadata of the analyses.

## Stages used in the article

| Analysis | Script | Main settings |
|---|---|---|
| SNP filtering | `run_all.sh` stages `qc`, `sitefilter`, `ld` | biallelic autosomal SNPs, QUAL ≥ 20, genotype DP 2–100, site-depth and excess-heterozygosity masks, MAF ≥ 0.05, call rate ≥ 0.90, PLINK `--indep-pairwise 50 10 0.2` |
| Relatedness | stage `relatedness` | KING-robust φ, threshold 0.177 |
| PCA | stage `pca` | PLINK 1.9; 20 PCs (82 birds), 10 PCs (28 Indonesian birds) |
| ADMIXTURE | stages `admixture`, `evaladmix`; `evaladmix_bestLL.sh` | K = 2–10, 10 seeds per K, 5-fold CV; evalAdmix on the highest-likelihood replicate |
| FST and NJ tree | `fst_allchr.sh` (with `run_fst_bootstrap.sh`) | Weir & Cockerham FST, 2,000 bootstrap replicates of 1 Mb blocks, NJ tree (ape) rooted on the spot-billed duck |
| TreeMix | stage `treemix` (`run_treemix.sh`) | m = 0–8, 10 replicates, `-global`, blocks of 500 SNPs, root spot-billed duck |
| *f*-statistics | stage `fstats`, `fast_fstats.py` | f3 with bias correction, f4 with spot-billed outgroup, block jackknife (500 SNPs) |
| Diversity | stage `diversity` | H_O, unbiased H_E, F_IS, pi (50 kb windows, 25 kb step) |
| ROH | `roh_bcftools.sh` | BCFtools/RoH, segments ≥ 500 kb and ≥ 50 SNPs, F_ROH over 1,159,704,892 bp |

Parameters are in `workflow/config/parameters.sh`. Run `bash workflow/run_all.sh --help` for usage.
Software versions are listed in the main README.

## Figures and tables

Scripts in `figures/` read the output folders of the workflow and write the figures in the working directory
(600 dpi PNG, PDF and TIFF). `groups.py` holds the group order, names, colours and symbols; `treemix_py.py` draws
TreeMix graphs with Matplotlib (port of the TreeMix R plotting function).

| Script | Input | Article |
|---|---|---|
| `fig1_sampling_map.py` | coordinates in the script (Basemap) | Figure 1 |
| `fig2_pca.py <run> <metadata> Figure2 <pca_28_dir>` | `<run>/03_pca/` (82 birds) and the folder of the 28-bird PCA | Figure 2 |
| `fig3_admixture.py <run> <metadata> 2 10 Figure3` | `04_admixture/cv_best_per_k.csv`, `04c_evaladmix_bestLL/` | Figure 3 |
| `fig4_fst.py <run> Figure4` | `05_bootstrap/` of `fst_allchr.sh` | Figure 4 |
| `fig5_gene_flow.py <run> 6 Figure5` | `06_treemix/`, `06b_fstats/` | Figure 5 |
| `fig6_diversity_roh.py <run> Figure6` | `07_diversity/`, `08_roh/` | Figure 6 |
| `figS1_admixture_cv.py <run> FigS1` | `04_admixture/`, `04c_evaladmix_bestLL/` | Figure S1 |
| `figS2_evaladmix.py <run> <metadata> FigS2` | `04c_evaladmix_bestLL/` | Figure S2 |
| `figS3_S4_treemix.py <run> FigS` | `06_treemix/` | Figures S3–S4 |

`tables/` holds the scripts for the *f*-statistic tables (all f3/f4 tests, the main and curated tables) and the
*f*4-ratio estimates (`f4ratio.py`, PMP Agrinak as a mixture of a Pekin-like and a Mojosari source).

Figures 1–6 produced by these scripts are identical, pixel for pixel, to the submitted figures. Figures S1–S4
reproduce the supplementary figures from the same data (S1 and S2 were redrawn with the scripts above; their values
are identical, the layout differs slightly). Figure 3 and Figure S2 show the ADMIXTURE replicate with the highest
log-likelihood per K (`workflow/evaladmix_bestLL.sh`); in Figure S1b a replicate counts as converged when its final
log-likelihood is within 10 units of the best one (any threshold between 4.4 and 3,880 gives the same counts).
