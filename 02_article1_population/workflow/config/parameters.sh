# Source this file from Bash. Environment overrides are retained.
CHR_SET=${CHR_SET:-39}   # duck: 39 autosomes (buffalo original: 24)
THREADS=${THREADS:-32}
MIN_QUAL=${MIN_QUAL:-20}
MIN_DP=${MIN_DP:-2}   # duck: birds sequenced at ~5x (buffalo original: 5); 5 would discard >50% of genotypes
MAX_DP=${MAX_DP:-100}
APPLY_DP=${APPLY_DP:-1}  # FORMAT/DP genotype masking; 0 reproduces the old omission.
MAF=${MAF:-0.05}
MISS=${MISS:-0.90}       # minimum site call rate, NOT maximum missing fraction
LD_WINDOW=${LD_WINDOW:-50}  # SNP count, not kb
LD_STEP=${LD_STEP:-10}
LD_R2=${LD_R2:-0.2}
N_PC=${N_PC:-20}       # duck set: first 20 PCs
K_MIN=${K_MIN:-2}
K_MAX=${K_MAX:-10}
N_REPS=${N_REPS:-10}
CV_FOLDS=${CV_FOLDS:-5}
SEED=${SEED:-20261015}
FST_WINDOW=${FST_WINDOW:-50000}
FST_STEP=${FST_STEP:-10000}
GROUP_COLUMN=${GROUP_COLUMN:-Group Label}
BLOCK_BP=${BLOCK_BP:-1000000}
N_BOOT=${N_BOOT:-2000}
MIN_CALLED=${MIN_CALLED:-2}
MAX_M=${MAX_M:-8}      # dedicated treemix_pipeline.sh setting; old main script used 5
REPS=${REPS:-10}
BLOCK_SIZE=${BLOCK_SIZE:-500}
ROOT=${ROOT:-SPOTBILLED}  # duck set: spot-billed duck as TreeMix outgroup
PYTHON=${PYTHON:-python3}
PLINK=${PLINK:-plink} # PLINK 1.9, used consistently
TREEMIX=${TREEMIX:-treemix}
ADMIXTURE=${ADMIXTURE:-admixture}
BCFTOOLS=${BCFTOOLS:-bcftools}
VCFTOOLS=${VCFTOOLS:-vcftools}
# --- Additional stages (Wang et al. 2026 Curr Biol; Soewandi et al. 2026 Anim Genet) ---------
# sitefilter: remove sites with INFO/DP < 0.5x or > 1.5x the median, and +/-5 kb around SNPs with
# excess heterozygosity (F < -0.95 and HWE exact test p < 1e-6; likely paralogues)
DP_LOW_FACTOR=${DP_LOW_FACTOR:-0.5}
DP_HIGH_FACTOR=${DP_HIGH_FACTOR:-1.5}
EXHET_F=${EXHET_F:--0.95}
EXHET_P=${EXHET_P:-0.000001}
EXHET_PAD=${EXHET_PAD:-5000}
MIN_CALLED_EXHET=${MIN_CALLED_EXHET:-10}
# relatedness: KING-robust phi (vcftools --relatedness2); 0.177 = first-degree threshold
REL_MAX_PHI=${REL_MAX_PHI:-0.177}
REL_FILTER=${REL_FILTER:-0}   # 0 = report only; 1 = remove related birds from later stages
# diversity: pi in 50 kb windows, 25 kb step (Soewandi et al. 2026)
PI_WINDOW=${PI_WINDOW:-50000}
PI_STEP=${PI_STEP:-25000}
# roh (shell/roh.sh): Beagle 4.1 gl= mode on FreeBayes FORMAT/GL (DR2 >= 0.95), MAF >= 0.01, PLINK --homozyg.
# Article 1 reports ROH from roh_bcftools.sh (BCFtools/RoH) instead.
BEAGLE=${BEAGLE:-beagle}
BEAGLE_MEM=${BEAGLE_MEM:-32g}
ROH_DR2=${ROH_DR2:-0.95}
ROH_MAF=${ROH_MAF:-0.01}
ROH_KB=${ROH_KB:-500}
ROH_SNP=${ROH_SNP:-50}
ROH_DENSITY=${ROH_DENSITY:-50}
ROH_GAP=${ROH_GAP:-1000}
ROH_WIN_SNP=${ROH_WIN_SNP:-50}
ROH_WIN_HET=${ROH_WIN_HET:-1}
ROH_WIN_MISS=${ROH_WIN_MISS:-5}
REF_FAI=${REF_FAI:-/path/to/GCF_047663525.1_IASCAAS_PekinDuck_T2T_genomic.fna.fai}
# evaladmix: ADMIXTURE model fit (Garcia-Erill & Albrechtsen 2020); binary compiled from
# github.com/GenisGE/evalAdmix (MIT licence)
EVALADMIX=${EVALADMIX:-evalAdmix}
# fstats: f3 and f4 tests (f4 ~ D statistic) with TreeMix threepop/fourpop, jackknife over BLOCK_SIZE SNPs
THREEPOP=${THREEPOP:-threepop}
FOURPOP=${FOURPOP:-fourpop}
FSTAT_OUTGROUP=${FSTAT_OUTGROUP:-}          # empty = use ROOT (SPOTBILLED)
FSTAT_Z=${FSTAT_Z:-3}
INDONESIA_GROUPS=${INDONESIA_GROUPS:-"ALABIO CIHATEUP DEBUNG PATEMON MOJOSARI PMP"}
