#!/bin/bash

# Name of analysis: Genotype imputation preparation, post-imputation QC and PRS construction
# Data needed:
#   genotype_final.bed
#   genotype_final.bim
#   genotype_final.fam
#   allele_frequencies.frq
#   reference_panel.legend.gz
#   reference_genome.fa
#   imputed_genotypes.vcf.gz
#   phenotype_and_covariates.tsv
#   PTSD_AFR_summary_statistics.txt
#   PTSD_EUR_summary_statistics.txt
#   PTSD_HNA_summary_statistics.txt
#   PTSD_TRANS_summary_statistics.txt
#   MDD_EUR_summary_statistics.txt
#   MDD_DIV_summary_statistics.txt
#   ANX_summary_statistics.txt

set -euo pipefail

# Step 1: Check allele alignment against the Phase 3 1000 Genomes GRCh38 reference
perl HRC-1000G-check-bim.pl \
  -b genotype_final.bim \
  -f allele_frequencies.frq \
  -r reference_panel.legend.gz \
  -g -p ALL

# Step 2: Convert the aligned PLINK dataset to VCF
plink --bfile genotype_final \
  --recode vcf bgz \
  --out genotype_for_imputation

# Step 3: Sort and check the VCF against the GRCh38 reference genome
bcftools sort genotype_for_imputation.vcf.gz -Oz -o genotype_sorted.vcf.gz
bcftools index genotype_sorted.vcf.gz
bcftools +fixref genotype_sorted.vcf.gz -- -f reference_genome.fa

# Step 4: Submit genotype_sorted.vcf.gz to the Michigan Imputation Server
# Phasing: Eagle
# Imputation: Minimac3
# Reference panel: 1000 Genomes Phase 3, GRCh38

# Step 5: Apply post-imputation quality control
plink --vcf imputed_genotypes.vcf.gz dosage=DS \
  --mach-r2-filter 0.8 2 \
  --maf 0.01 \
  --geno 0.03 \
  --make-bed \
  --out imputed_genotype_qc

# Step 6: Construct the African-ancestry PTSD PRS
Rscript PRSice.R \
  --prsice PRSice_linux \
  --base PTSD_AFR_summary_statistics.txt \
  --target imputed_genotype_qc \
  --pheno phenotype_and_covariates.tsv \
  --cov phenotype_and_covariates.tsv \
  --clump-kb 500 --clump-r2 0.3 \
  --lower 0.0001 --upper 1 --interval 0.01 \
  --out PTSD_AFR

# Step 7: Construct the European-ancestry PTSD PRS
Rscript PRSice.R --prsice PRSice_linux --base PTSD_EUR_summary_statistics.txt \
  --target imputed_genotype_qc --pheno phenotype_and_covariates.tsv \
  --cov phenotype_and_covariates.tsv --clump-kb 500 --clump-r2 0.3 \
  --lower 0.0001 --upper 1 --interval 0.01 --out PTSD_EUR

# Step 8: Construct the Hispanic/Latin American-ancestry PTSD PRS
Rscript PRSice.R --prsice PRSice_linux --base PTSD_HNA_summary_statistics.txt \
  --target imputed_genotype_qc --pheno phenotype_and_covariates.tsv \
  --cov phenotype_and_covariates.tsv --clump-kb 500 --clump-r2 0.3 \
  --lower 0.0001 --upper 1 --interval 0.01 --out PTSD_HNA

# Step 9: Construct the multi-ancestry PTSD PRS
Rscript PRSice.R --prsice PRSice_linux --base PTSD_TRANS_summary_statistics.txt \
  --target imputed_genotype_qc --pheno phenotype_and_covariates.tsv \
  --cov phenotype_and_covariates.tsv --clump-kb 500 --clump-r2 0.3 \
  --lower 0.0001 --upper 1 --interval 0.01 --out PTSD_TRANS

# Step 10: Construct the European-ancestry MDD PRS
Rscript PRSice.R --prsice PRSice_linux --base MDD_EUR_summary_statistics.txt \
  --target imputed_genotype_qc --pheno phenotype_and_covariates.tsv \
  --cov phenotype_and_covariates.tsv --clump-kb 500 --clump-r2 0.3 \
  --lower 0.0001 --upper 1 --interval 0.01 --out MDD_EUR

# Step 11: Construct the diverse-ancestry MDD PRS
Rscript PRSice.R --prsice PRSice_linux --base MDD_DIV_summary_statistics.txt \
  --target imputed_genotype_qc --pheno phenotype_and_covariates.tsv \
  --cov phenotype_and_covariates.tsv --clump-kb 500 --clump-r2 0.3 \
  --lower 0.0001 --upper 1 --interval 0.01 --out MDD_DIV

# Step 12: Construct the European-ancestry anxiety disorder PRS
Rscript PRSice.R --prsice PRSice_linux --base ANX_summary_statistics.txt \
  --target imputed_genotype_qc --pheno phenotype_and_covariates.tsv \
  --cov phenotype_and_covariates.tsv --clump-kb 500 --clump-r2 0.3 \
  --lower 0.0001 --upper 1 --interval 0.01 --out ANX

