# Article 2: selection signatures, ROH islands and candidate markers in Debung ducks

Code for *Genomic signatures of differentiation, runs-of-homozygosity islands and candidate diagnostic markers in
Debung ducks (Anas platyrhynchos), an unrecognised local population from Madura, Indonesia* (Prasetyo et al., submitted).

All analyses start from the files produced by the population-genomics workflow of article 1 (`../02_article1_population`):
the autosomal VCF of the 82 birds (MAF ≥ 0.05, call rate ≥ 0.90, before LD pruning; 10,964,006 SNPs),
the sample list of each of the 16 groups, and the BCFtools/RoH segments.

## Folder layout

```
03_article2_debung/
├── server/   steps run on the computing server (VCFtools, BCFtools); write to data/
├── local/    variant-consequence annotation (BCFtools/csq)
├── scripts/  Python analysis and figures; read data/, write results/
├── config/   autosome list of the reference, BED of the 97 candidate regions
├── data/     inputs (not in the repository; see below)
└── results/  outputs (not in the repository)
```

Set `DEBUNG_BASE` to use another folder for `data/` and `results/`; by default the scripts use this folder.

## Inputs (`data/`)

| Folder | Content | Produced by |
|---|---|---|
| `01_fst_pi_scan/` | `pop/` group lists; `fst/DEBUNG_vs_<GROUP>.windowed.weir.fst`; `pi/<GROUP>.windowed.pi` | `server/01_fst_pi_scan.sh` |
| `04_control_scan/fst/` | `<FOCAL>_vs_<GROUP>.windowed.weir.fst` for the five other Indonesian populations | `server/02_per_population_fst.sh` |
| `03_markers/` | `markers_af.tsv`, `candidates_af.tsv`, sites-only VCFs, `*.bcsq.tsv` | `server/03_marker_allele_frequencies.sh`, `local/annotate_consequences.sh` |
| `02_roh/` | `roh_all.hom` (BCFtools/RoH segments ≥ 500 kb, ≥ 50 SNPs), `samples.fam`, `per_sample_roh.tsv` | article 1 workflow, ROH stage |
| `annotation/` | NCBI RefSeq GFF3 of GCF_047663525.1 (release RS_2025_03) and `csq.gff3.gz` | NCBI; `local/annotate_consequences.sh` |
| `ref/` | `ref.fa` (+ `.fai`), Pekin duck T2T assembly GCF_047663525.1 | NCBI |

## Run order

```bash
# server
VCF=/path/autosomal.vcf.gz POPDIR=/path/05_fst/pop bash server/01_fst_pi_scan.sh
VCF=/path/autosomal.vcf.gz bash server/02_per_population_fst.sh
VCF=/path/autosomal.vcf.gz bash server/03_marker_allele_frequencies.sh
# local (after copying data/ from the server)
bash local/annotate_consequences.sh
python3 scripts/01_build_window_table.py
python3 scripts/02_candidate_regions.py
python3 scripts/03_annotate_candidates.py
python3 scripts/04_roh_islands.py
python3 scripts/05_roh_overlap_permutation.py
python3 scripts/06_markers_and_effects.py
python3 scripts/07_per_population_scans.py
python3 scripts/08_overlap_between_populations.py
python3 scripts/09_roh_overlap_sensitivity.py
python3 scripts/10_debung_patemon_regions.py
for f in scripts/fig*.py; do python3 $f; done
```

Steps 03_marker_allele_frequencies.sh and the scripts after 02 use the 97 candidate regions, so the server step 3
is run after `02_candidate_regions.py` (the BED in `config/` is the one used in the article).

## Scripts and manuscript items

| Script | Output (`results/`) | Manuscript |
|---|---|---|
| `01_build_window_table.py` | `windows_debung.tsv.gz` (FST, Z-FST, pi per 50 kb window) | Methods |
| `02_candidate_regions.py` | `windows_composite.tsv.gz`, `candidate_regions.tsv`, `thresholds.txt` | Results; Table 1 |
| `03_annotate_candidates.py` | `candidate_genes.tsv`, `candidate_regions_annotated.tsv`, gene lists | Table S1, Table S5 |
| `04_roh_islands.py` | `roh_incidence_10kb.tsv.gz`, `debung_roh_islands.tsv` | Table S3 |
| `05_roh_overlap_permutation.py` | `roh_overlap_permutation.txt` (33 of 97; 4.35-fold) | Results |
| `06_markers_and_effects.py` | `debung_markers_all.tsv.gz`, `candidate_protein_altering.tsv`, workbook | Table 2, Table S6, Table S8 |
| `07_per_population_scans.py` | `control_scan_summary.tsv`, `control_scan_regions.tsv`, `scan_per_breed/` | Table S9 |
| `08_overlap_between_populations.py` | `scan_per_breed/regions_overlap.tsv`, `overlap_summary.tsv` | Results |
| `09_roh_overlap_sensitivity.py` | `roh_overlap_sensitivity.tsv` (eight scenarios, Benjamini–Hochberg) | Table S4 |
| `10_debung_patemon_regions.py` | `Debung_vs_Patemon_regions.tsv` | Table S2 |
| `fig1_genome_scan.py` | `figures/Figure1.*` | Figure 1 |
| `fig2_roh_islands.py` | `figures/Figure2.*` | Figure 2 |
| `fig3_pi_profiles.py` | `figures/Figure3.*`, `pi_profiles_summary.tsv` | Figure 3 |
| `fig4_marker_frequencies.py` | `figures/Figure4.*` | Figure 4 |
| `fig5_figS3_per_population_scans.py` | `figures/Figure5_per_population_scan.*`, `figures/FigureS3_overlap_matrix.*` | Figure 5, Figure S3 |
| `figS1_nroh_sroh.py` | `figures/FigureS1.*`, `roh_nroh_sroh_summary.tsv` | Figure S1 |
| `figS2_pairwise_fst.py` | `figures/FigureS2_pairwise_fst.*`, `fst_pairs_indonesia_summary.tsv` | Figure S2 |

`groups.py` holds group order, names and colours; `refseq_gff_to_csq.py` converts the RefSeq GFF3 for BCFtools/csq.

## Main parameters

- Windows: 50 kb, 10 kb step (VCFtools 0.1.17 `--fst-window-size 50000 --fst-window-step 10000`, `--window-pi`);
  weighted Weir & Cockerham FST; negative FST set to 0; windows with ≥ 50 SNPs in all 15 comparisons (89,467).
- Z-FST = (FST − mean)/SD within each comparison; mean Z-FST over 15 comparisons; mean log2(pi_group/pi_Debung)
  with a pseudocount equal to the smallest non-zero pi (4.44 × 10^-7); windows without a variable site in a group: pi = 0.
- Candidate windows: top 1% mean Z-FST (≥ 1.961) and top 5% mean log2 pi ratio (≥ 1.645); adjacent windows merged.
- ROH islands: 10 kb bins with ROH incidence ≥ 99th percentile (4 or 5 of 5 Debung birds), ≥ 100 kb.
- Overlap test: each region placed at random on its own chromosome, 10,000 permutations,
  P = (n ≥ observed + 1)/(10,000 + 1); seven sensitivity scenarios with Benjamini–Hochberg correction.
- Markers: |AF_Debung − AF_other 77| ≥ 0.8, ≥ 8 called alleles in Debung and ≥ 108 in the other birds;
  diagnostic = 1.0 / ≤ 0.05 / ≤ 0.10 (Debung / other 77 / Patemon); partially diagnostic = ≥ 0.90 / ≤ 0.10 / ≤ 0.20.
- Variant consequences: BCFtools/csq 1.19 in local mode (`-l`) on sites-only VCFs.

## Functional enrichment

Enrichment was run with g:Profiler (version e114_eg62_p19; web service) for the 159 named protein-coding genes
(`results/genes_named_protein_coding.txt`) against the custom background of 13,420 named protein-coding genes
(`results/background_named_protein_coding.txt`), with the duck (*Anas platyrhynchos*) and chicken (*Gallus gallus*)
annotations, GO (BP, MF, CC), KEGG and Reactome, and g:SCS correction. Nominal P values of non-significant terms are the
one-sided hypergeometric probability `scipy.stats.hypergeom.sf(k - 1, N, K, n)` with k = intersection, N = effective
domain, K = term size and n = query size reported by g:Profiler.

## Software

Python 3.13.18, pandas 3.0.5, NumPy 2.3.5, SciPy 1.18.1, Matplotlib 3.10.9, openpyxl 3.1.5; VCFtools 0.1.17;
BCFtools 1.24 (server) and 1.19 (csq).

## Check

Running all scripts from the input files reproduced every table in `results/` (identical files) and Figures 1, 5,
S2 and S3 of the submitted article pixel for pixel; Figures 2–4 and S1 are regenerated from the same data at 600 dpi.
