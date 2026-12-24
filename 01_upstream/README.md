# Read processing, mapping and joint variant calling

1. **Public data.** Reads of the 56 public samples were downloaded from NCBI SRA, DDBJ and the Genome Sequence
   Archive (accessions in `../metadata/samples_84.csv`) and limited to about 6.5× raw coverage by keeping the same
   number of read pairs from R1 and R2.
2. **Mapping.** All samples were processed with the Snakemake workflow
   [population_variant_calling](https://github.com/rinaldi-rpy/population_variant_calling) (R. Rinaldi):
   fastp (sliding window 4 bp, mean quality 20, automatic adapter detection, reads < 50 bp removed),
   BWA-MEM2 to GCF_047663525.1, samblaster `--removeDups`, Qualimap 2.
   `config_public56.yaml` is the configuration used for the public samples; the 28 Indonesian birds were mapped
   earlier with the same workflow (from the provider's cleaned reads).
3. **Joint calling.** `freebayes_84.sh` downsamples DB1 (9.0×) and MD3 (10.6×) to about 5×, checks the 84 BAM files
   and calls variants jointly with FreeBayes in 100 kb regions in parallel
   (`--use-best-n-alleles 4 --min-base-quality 10 --min-alternate-fraction 0.2 --haplotype-length 0 --ploidy 2
   --min-alternate-count 2`), keeping sites with QUAL > 20. It uses `freebayes-parallel.sh` and
   `fasta_generate_regions.py` from the workflow above.

Paths in both files are placeholders (`/path/to/work`); set them for your system.
