# 2. Introgression (ABBA-BABA tests)

Requires [samtools](https://github.com/samtools/samtools), Python 3 (biopython, pandas), [UCSC Kent utilities](https://github.com/ucscGenomeBrowser/kent) (`faToVcf`), [Dsuite](https://github.com/millanek/Dsuite) and R.

Each test uses a triad (three ingroup samples, P1–P3) and an outgroup. The sets file for each triad lists the four samples, one per line, with their roles (`Species1`, `Species2`, `Species3`, `Outgroup`), arranged following the species tree topology (`01_discordance/`). All tests use a fixed four-taxon tree:

```
(((Species1,Species2),Species3),Outgroup);
```

## 2.1 ABBA-BABA tests with Dsuite

For each triad:

1. Extract the four samples from the alignment with samtools:

   ```bash
   samtools faidx alignment.fas sample1 sample2 sample3 outgroup > triad.fasta
   ```

2. Identify biallelic SNPs with `extract_snps.py` from [eroycroft/genome_scripts](https://github.com/eroycroft/genome_scripts).

3. Convert the SNP alignment to VCF with `faToVcf` from the UCSC Kent utilities.

4. Run Dsuite Dtrios:

   ```bash
   Dsuite Dtrios triad.vcf triad_sets.txt -o triad -t fixed_tree.newick
   ```

`abba_run.sh` is the loop template used to run all triads (samtools → VCF → Dsuite) and compile the results. It is shown with snp-sites for the VCF step; for the 1272-exon dataset, VCFs were made with steps 2–3. Set the paths at the top of the script for each analysis.

Combine the Dsuite results of all triads into one table:

```bash
python combine_txt2csv.py results/ vcfucsc_combined_dsuite.csv
```

Holm-Bonferroni correction of the p-values within each set of tests:

```bash
Rscript D_stats_pholm.R
```

## 2.2 Subsampling informative sites

Tests whether the number of ABBA-BABA informative sites affects D-statistic inference, by subsampling 50, 100 and 200 sites per triad in the 1272-exon dataset. Modified from Singhal et al. (2021) ([singhal/bird_hyb](https://github.com/singhal/bird_hyb/)).

For each triad FASTA (from step 1 above):

1. Extract all biallelic SNPs with their locus and position with modified `extract_snps.py` from [eroycroft/genome_scripts](https://github.com/eroycroft/genome_scripts):

   ```bash
   python3 extract_snps_positions2.py \
     --fasta triad.fasta \
     --partitions RatPartitions2.nex \
     --out-prefix triad \
     --all-snps
   ```

2. Convert to a haploid VCF:

   ```bash
   python3 fasta2vcfhaploid.py triad_rep1_nucleotides.fasta triad_rep1_loci_positions.txt triad.vcf
   ```

3. Calculate allele-frequency ABBA and BABA values per site. The first four samples in the VCF are used as P1, P2, P3 and outgroup, in the order given to samtools in step 1:

   ```bash
   mkdir -p 31dstat_hap_AF
   for vcf in 31vcfs_pos_hap/*.vcf; do
     python3 calc_dstat_mod_AF2.py --vcf "$vcf" \
       --out 31dstat_hap_AF/"$(basename "${vcf%.vcf}").csv"
   done
   ```

4. Subsample sites, recalculate D with 100 bootstrap replicates, and compare the subsampled, full and Dsuite results:

   ```bash
   Rscript dstat_subsampling.R
   ```

   Loci with more than five informative sites are excluded before subsampling.

