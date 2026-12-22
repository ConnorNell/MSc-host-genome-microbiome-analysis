#!/bin/bash

# Name of analysis: Genome-wide genotype quality control and relatedness assessment
# Data needed:
#   genotype_data.bed
#   genotype_data.bim
#   genotype_data.fam  (case-control phenotype must be coded)
#   high_ld_regions.txt
#   genotype_heterozygosity_qc.R
#   plink
#   R with ggplot2

set -euo pipefail

# Step 1: Remove variants assigned to chromosomes 0, 24 and 26
awk '$1=="0" || $1=="24" || $1=="26" {print $2}' genotype_data.bim > excluded_chromosomes.txt

plink --bfile genotype_data \
  --exclude excluded_chromosomes.txt \
  --make-bed \
  --out genotype_no_chr0_24_26

# Step 2: Report variant missingness, differential missingness, MAF and HWE
plink --bfile genotype_no_chr0_24_26 --missing --out initial_variant_missingness
plink --bfile genotype_no_chr0_24_26 --test-missing --out initial_differential_missingness
plink --bfile genotype_no_chr0_24_26 --freq --out initial_maf
plink --bfile genotype_no_chr0_24_26 --hardy --out initial_hwe

# Step 3: List variants failing the initial variant-level thresholds
awk 'NR>1 && $5>0.03 {print $2}' initial_variant_missingness.lmiss > variant_missingness_exclusions.txt
awk 'NR>1 && $5<0.01 {print $2}' initial_maf.frq > low_maf_exclusions.txt
awk 'NR>1 && $9<1e-6 {print $2}' initial_hwe.hwe > hwe_exclusions.txt

# Step 4: List variants with differential missingness between cases and controls
awk 'NR>1 && $5<0.05 {print $2}' initial_differential_missingness.missing > differential_missingness_exclusions.txt

# Step 5: Apply the first round of variant-level filtering
plink --bfile genotype_no_chr0_24_26 \
  --geno 0.03 \
  --maf 0.01 \
  --hwe 1e-6 \
  --make-bed \
  --out variant_qc_round1

# Step 6: Repeat variant-level filtering to confirm thresholds are met
plink --bfile variant_qc_round1 \
  --geno 0.03 \
  --maf 0.01 \
  --hwe 1e-6 \
  --make-bed \
  --out variant_qc_round2

# Step 7: Exclude variants with differential missingness
plink --bfile variant_qc_round2 \
  --exclude differential_missingness_exclusions.txt \
  --make-bed \
  --out variant_qc_no_differential_missingness

# Step 8: Recheck differential missingness and remove any remaining variants
plink --bfile variant_qc_no_differential_missingness \
  --test-missing \
  --out differential_missingness_check1
awk 'NR>1 && $5<0.05 {print $2}' differential_missingness_check1.missing > differential_missingness_exclusions2.txt

plink --bfile variant_qc_no_differential_missingness \
  --exclude differential_missingness_exclusions2.txt \
  --make-bed \
  --out variant_qc_round3

# Step 9: Reapply variant-level filters after differential-missingness removal
plink --bfile variant_qc_round3 \
  --geno 0.03 \
  --maf 0.01 \
  --hwe 1e-6 \
  --make-bed \
  --out variant_qc_round4

# Step 10: Check participant missingness and heterozygosity
plink --bfile variant_qc_round4 --missing --out participant_qc
plink --bfile variant_qc_round4 --het --out participant_qc

# Step 11: Identify participants with >1% missing genotypes or heterozygosity
#          more than 3 standard deviations from the cohort mean; save a QC plot
Rscript genotype_heterozygosity_qc.R participant_qc.imiss participant_qc.het participant_exclusions.txt heterozygosity_vs_missingness.png

# Step 12: Remove participant-level QC failures
plink --bfile variant_qc_round4 \
  --remove participant_exclusions.txt \
  --make-bed \
  --out participant_qc_removed

# Step 13: Reapply variant-level filters after participant exclusions
plink --bfile participant_qc_removed \
  --geno 0.03 \
  --maf 0.01 \
  --hwe 1e-6 \
  --make-bed \
  --out variant_qc_after_participant1

# Step 14: Check and remove differential-missingness variants again
plink --bfile variant_qc_after_participant1 --test-missing --out differential_missingness_check2
awk 'NR>1 && $5<0.05 {print $2}' differential_missingness_check2.missing > differential_missingness_exclusions3.txt

plink --bfile variant_qc_after_participant1 \
  --exclude differential_missingness_exclusions3.txt \
  --make-bed \
  --out variant_qc_after_participant2

# Step 15: Check reported and genetically inferred sex
plink --bfile variant_qc_after_participant2 --check-sex --out sex_concordance
awk 'NR>1 && $5=="PROBLEM" {print $1, $2}' sex_concordance.sexcheck > sex_discordance_exclusions.txt

plink --bfile variant_qc_after_participant2 \
  --remove sex_discordance_exclusions.txt \
  --make-bed \
  --out genotype_sex_qc

# Step 16: Reapply variant-level filters after sex exclusions
plink --bfile genotype_sex_qc \
  --geno 0.03 \
  --maf 0.01 \
  --hwe 1e-6 \
  --make-bed \
  --out variant_qc_after_sex

# Step 17: Check and remove differential-missingness variants again
plink --bfile variant_qc_after_sex --test-missing --out differential_missingness_check3
awk 'NR>1 && $5<0.05 {print $2}' differential_missingness_check3.missing > differential_missingness_exclusions4.txt

plink --bfile variant_qc_after_sex \
  --exclude differential_missingness_exclusions4.txt \
  --make-bed \
  --out genotype_before_relatedness

# Step 18: Prune variants for relatedness assessment and PCA
plink --bfile genotype_before_relatedness \
  --exclude high_ld_regions.txt \
  --range \
  --indep-pairwise 50 5 0.2 \
  --out ld_pruning

plink --bfile genotype_before_relatedness \
  --extract ld_pruning.prune.in \
  --make-bed \
  --out genotype_ld_pruned

# Step 19: Identify related participant pairs
plink --bfile genotype_ld_pruned --genome --out relatedness
awk 'NR>1 && $10>0.1875 {print $1, $2}' relatedness.genome | sort -u > related_participants_to_remove.txt

# Step 20: Remove the first-listed participant from each related pair
plink --bfile genotype_before_relatedness \
  --remove related_participants_to_remove.txt \
  --make-bed \
  --out genotype_unrelated

# Step 21: Reapply variant-level filters after relatedness exclusions
plink --bfile genotype_unrelated \
  --geno 0.03 \
  --maf 0.01 \
  --hwe 1e-6 \
  --make-bed \
  --out genotype_final_qc

# Step 22: Check and remove differential-missingness variants in the final data
plink --bfile genotype_final_qc --test-missing --out final_differential_missingness
awk 'NR>1 && $5<0.05 {print $2}' final_differential_missingness.missing > final_differential_missingness_exclusions.txt

plink --bfile genotype_final_qc \
  --exclude final_differential_missingness_exclusions.txt \
  --make-bed \
  --out genotype_final

# Step 23: Generate principal components for downstream analyses
plink --bfile genotype_final \
  --exclude high_ld_regions.txt \
  --range \
  --indep-pairwise 50 5 0.2 \
  --out final_ld_pruning

plink --bfile genotype_final \
  --extract final_ld_pruning.prune.in \
  --pca 20 \
  --out genotype_principal_components
