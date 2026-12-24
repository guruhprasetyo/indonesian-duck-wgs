# Whole-genome sequencing of Indonesian local ducks

Analysis code for two companion articles on whole-genome resequencing of six Indonesian duck populations
(Alabio, Cihateup, Debung, Mojosari, Patemon and PMP Agrinak; 28 birds) analysed together with 54 public genomes of
Asian domestic and wild ducks (82 birds in 16 groups), mapped to the Pekin duck T2T assembly GCF_047663525.1.

| Folder | Content | Article |
|---|---|---|
| [`01_upstream/`](01_upstream) | read processing, mapping and joint variant calling (84 birds) | 1 and 2 |
| [`02_article1_population/`](02_article1_population) | SNP filtering, relatedness, PCA, ADMIXTURE, FST and NJ tree, TreeMix, *f*-statistics, diversity, ROH | 1 |
| [`03_article2_debung/`](03_article2_debung) | Debung FST/pi genome scan, ROH islands, overlap tests, candidate genes and markers, per-population scans | 2 |
| [`metadata/`](metadata) | the 84 sequenced birds: group, origin and accession | 1 and 2 |

Articles

1. Prasetyo G, Natsir MH, Kuswati K, Wahjuningsih S, Hamiyanti AA, Ulfah M, Nurgiartiningsih VMA. Whole-genome
   resequencing reveals a distinct genetic lineage, historical gene flow and conservation priorities in Indonesian
   local ducks (*Anas platyrhynchos*). Submitted.
2. Prasetyo G, Natsir MH, Kuswati K, Wahjuningsih S, Hamiyanti AA, Ulfah M, Nurgiartiningsih VMA. Genomic signatures
   of differentiation, runs-of-homozygosity islands and candidate diagnostic markers in Debung ducks
   (*Anas platyrhynchos*), an unrecognised local population from Madura, Indonesia. Submitted.

## Data

Raw reads of the 28 Indonesian ducks: NCBI Sequence Read Archive, BioProject [PRJNAxxxxxx].
Public reads: NCBI SRA, DDBJ and the Genome Sequence Archive; accessions in `metadata/samples_84.csv`.
Two Laotian samples (CRR135452, CRR135453) were called jointly but excluded from all analyses (high missingness).
Reference genome: Pekin duck T2T assembly GCF_047663525.1 (IASCAAS_PekinDuck_T2T) and its RefSeq annotation.
Large intermediate files (BAM, VCF) are not stored here.

## Workflows used

Read processing, mapping and variant calling, and the population-genomic analyses of article 1, were adapted from the
workflows of R. Rinaldi and C. Pita Barros (Wageningen University & Research):
[population_variant_calling](https://github.com/rinaldi-rpy/population_variant_calling) and
[downstream_bioinformatic](https://github.com/rinaldi-rpy/downstream_bioinformatic).
Changes made for the duck data are listed in each folder.

## Software

fastp 1.3.6, BWA-MEM2 2.2.1, samblaster 0.1.26, SAMtools 1.24, Qualimap 2.3, Snakemake 9.26.1, FreeBayes 1.3.10,
BCFtools 1.24, VCFtools 0.1.17, PLINK 1.90b6.21, ADMIXTURE 1.3.0, evalAdmix (commit 1c1e882), TreeMix 1.13,
R 4.5.2 (ape 5.8.1), Python 3.13 (pandas 3.0, NumPy 2.3, SciPy 1.18, Matplotlib 3.10). See `requirements.txt`.

## Citation

Please cite the article(s) and this repository (see `CITATION.cff`; DOI: [Zenodo DOI]).

## Funding

Indonesia Endowment Fund for Education (LPDP), grant SKPB-5839/LPDP/LPDP.3/2024.

## Licence

MIT (see `LICENSE`). The adapted third-party workflows keep the terms set by their authors.
