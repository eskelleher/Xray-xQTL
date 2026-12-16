# Xray-xQTL
this respository includes all scripts required for QTL analysis of Xray tolerance in Drosophila, associated RNA-seq data of radiotolerant and radiosensitive strains and statistical analysis of knockdown phenotypes. The scripts are described more completely below.

# xQTL analysis:

xQTL analysis in the DSPR involves three major stages: 1) SNPs calling and QC,  2) Estimation of haplotype frequencies throughout the genome from pooled sequencing samples based on aforementioned SNP calls, 3) Detection of QTL based on systematic changes in haplotype frequencies in experimental samples when compared to controls at particular genomic positions. The scripts for the of these stages are outlined below. 

# 1) SNP calls and QC

AlignAndIndex.sh takes fastq reads and aligns them to the dm6 references, sorts and indexes the alignments. The script is shown with file names for the first control samples, you will need to modify the file names as necessary for other samples. 

callSNP.sh estimates the allele frequency and read counts in all samples for all SNPs. It requires bam files of all samples as well as the DSPR founders, aligned to the same references (we used dm6) as input. It requires bcftools to run, as well as two perl scripts accuracy.freqtab.pl and accuracy.counttab.pl. These scripts are available from the original DSPR xQTL GitHub: https://github.com/tdlong/fly_XQTL

Granny-test.R was provided to us by Tony Long, but we have annotated the script. It performs quality control on the SNP calls by retaining only those SNPs that 1) can be genotyped in all founders and 2) have low heterozygosity in all the founders. Even your granny would believe that these are SNPs.

# 2) Haplotype frequency estimates

haplotyper.justthehapfreq.slurm.sh, haplotyper.justhapfreq2.R, haplotyper.justhapfreq.code.R were obtained from the original DSPR QTL GitHub repository https://github.com/tdlong/fly_XQTL
 The first two scripts and slurm and R wrapper for the third script (“…code.R”), which uses limSolve to estimate the haplotype frequencies of all 8 founders in genomic windows of a specified size in all the pooled experimental samples. These nested scripts require 3 input files:

samples.txt (tab-delimited list of sample abbreviations and preferred output file names),  ff1.txt (table delimited file of founder sample names) and SNP.accuracy.freqXrayF.txt (QF filtered SNPs from Granny_SNP.R). The SNP file is very large, hence we only provide a truncated sample file in the repository. 

The output of these nested scripts are individual haplotype files, which we compiled into the single combined files “all haps.*.txt” These are used as input for QTL mapping section. 

# 3) QTL mapping and haplotype phasing

LOD.R this script calculates LOD scores throughout the genome based on the following linear model: 

afreq~founder+founder:trt+founder:rep 

where afreq refers to the arcsin transformed haplotype frequency, founder refers to the founder (B1-B8), treatment refers to irradiated (T) or control (C) and replicates is A-D. It also calculates the number of unique haplotypes at each position so that haplotype uncertainty can be easily visualized on the LOD plot.

LOD_haplogroup.R this script offers two important modifications to standard QTL mapping. 1) It compares three window sizes for estimation of haplotype frequencies, 200 Kb (standard), 500 Kb and 1 Mb. It further modifies haplotype frequency data to account for haplotypes that cannot be resolved by combining them into haplogroups. Genotype to phenotype associations are then detected using haplogroup allele frequency changes in experimental vs control populations at particular positions. 

This script also calculates and visualizes that ratio of the haplogroup frequency in replicate experimental and control populations to isolate haplogroups that increase or decrease as a consequence of artificial selection. It investigates how robust the LOD peak is to the removal of particular haplogroups from the data, thereby showing which are most important for driving the LOD peak. 


# 4) Identification of candidate variants

variants.R relates variants in the QTL that differ between the B6 and B7 haplotypes to their predicted effects from variant effect predictor. It requires the following input files:

VEP.csv
genos.annotated.curated.csv
split.filtered.B6neB7.vcf
QTL_expression.txt

# 5) RNAseq

haplotype_map_pairs.R visualizes the haplotype relationships between RIL pairs selected for RNA-seq. It requires HMM genotypes from the DSPR RILs (King et. al 2012, Genome Research) as an input.

Input files for DESeq and WGCNA analyses of gene expression are in the RNA-seq/data/WGCNA folder. These files quantify transcript abundance for all samples generated through kallisto alignment to the dm6 transcriptome. They are required to run the DESeq.R and WGCNA.R scripts. The WGCNA.R script also requires FLYBASE-tx2gn-FULL.csv (relates transcript counts to gene counts) and gene_expression_dataframe.csv (metadata for expression analyses.

Input files for GO analyses are in RNA-seq/data/GO analysis. These are lists of genes in QTL containing modules that can be analyzed for GO enrichment using GO_enrichment.R

# 6) Radiosensitivity of candidate gene knock downs. 

Data and scripts for two different drivers is provided, Act-Gal4 and Da-Gal4. Raw data are in the data-files subfolder, whereas the Rscript for statistical analysis and graphing is in R-scripts subfolder


