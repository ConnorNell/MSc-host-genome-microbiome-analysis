#!/bin/bash
#SBATCH --job-name=genotype_qc
#SBATCH --output=genotype_qc_%j.out
#SBATCH --error=genotype_qc_%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

# Generalised PLINK 1.9 quality-control workflow.
# Usage: bash 01_genotype_quality_control.sh <input_prefix> <output_directory>
#
# Before the second section is run, provide:
#   lists/heterozygosity_fail.txt  FID and IID for heterozygosity exclusions
#   lists/high_ld_hg19.txt         PLINK range file of recognised high-LD regions
#   lists/related_remove.txt       one FID and IID selected from each related pair

set -euo pipefail

INPUT_PREFIX=${1:?"Provide the input PLINK prefix"}
OUT_DIR=${2:?"Provide the output directory"}

mkdir -p "$OUT_DIR/data" "$OUT_DIR/qc" "$OUT_DIR/lists"

DATA="$OUT_DIR/data"
QC="$OUT_DIR/qc"
LISTS="$OUT_DIR/lists"

module load plink/1.9

# Remove variants assigned to non-analysis chromosome codes.
awk '$1=="0" || $1=="24" || $1=="26" {print $2}' \
  "${INPUT_PREFIX}.bim" > "$LISTS/non_analysis_chromosomes.txt"

plink \
  --bfile "$INPUT_PREFIX" \
  --exclude "$LISTS/non_analysis_chromosomes.txt" \
  --make-bed \
  --out "$DATA/autosomal_and_x_input"

# Record missingness and differential missingness before filtering.
plink \
  --bfile "$DATA/autosomal_and_x_input" \
  --missing \
  --out "$QC/pre_filter_missingness"

plink \
  --bfile "$DATA/autosomal_and_x_input" \
  --test-missing \
  --out "$QC/pre_filter_differential_missingness"

awk 'NR>1 && $5<0.05 {print $2}' \
  "$QC/pre_filter_differential_missingness.missing" \
  > "$LISTS/differential_missingness_fail.txt"

# Variant-level QC: missingness >3%, MAF <1%, HWE p<1e-6,
# and differential missingness p<0.05.
plink \
  --bfile "$DATA/autosomal_and_x_input" \
  --geno 0.03 \
  --maf 0.01 \
  --hwe 1e-6 \
  --exclude "$LISTS/differential_missingness_fail.txt" \
  --make-bed \
  --out "$DATA/variant_qc"

# Generate participant missingness and heterozygosity statistics.
plink --bfile "$DATA/variant_qc" --missing --out "$QC/participant_missingness"
plink --bfile "$DATA/variant_qc" --het --out "$QC/participant_heterozygosity"

# Exclude participant missingness failures (>1%).
awk 'NR>1 && $6>0.01 {print $1, $2}' \
  "$QC/participant_missingness.imiss" > "$LISTS/missingness_fail.txt"

plink \
  --bfile "$DATA/variant_qc" \
  --remove "$LISTS/missingness_fail.txt" \
  --make-bed \
  --out "$DATA/participant_missingness_qc"

# Heterozygosity failures were defined as observations outside three standard
# deviations of the cohort mean in R and supplied as a two-column PLINK list.
if [[ -s "$LISTS/heterozygosity_fail.txt" ]]; then
  plink \
    --bfile "$DATA/participant_missingness_qc" \
    --remove "$LISTS/heterozygosity_fail.txt" \
    --make-bed \
    --out "$DATA/heterozygosity_qc"
else
  echo "Missing $LISTS/heterozygosity_fail.txt" >&2
  exit 1
fi

# Assess sex concordance and remove discordant participants.
plink --bfile "$DATA/heterozygosity_qc" --check-sex --out "$QC/sex_check"
awk 'NR>1 && $5=="PROBLEM" {print $1, $2}' \
  "$QC/sex_check.sexcheck" > "$LISTS/sex_discordance_fail.txt"

plink \
  --bfile "$DATA/heterozygosity_qc" \
  --remove "$LISTS/sex_discordance_fail.txt" \
  --make-bed \
  --out "$DATA/individual_qc"

# LD-pruned data are used only to assess relatedness and population structure.
plink \
  --bfile "$DATA/individual_qc" \
  --exclude "$LISTS/high_ld_hg19.txt" --range \
  --indep-pairwise 50 5 0.2 \
  --out "$QC/ld_pruning"

plink \
  --bfile "$DATA/individual_qc" \
  --extract "$QC/ld_pruning.prune.in" \
  --make-bed \
  --out "$DATA/ld_pruned"

plink --bfile "$DATA/ld_pruned" --genome --out "$QC/relatedness"
awk 'NR>1 && $10>0.1875 {print $1, $2, $3, $4, $10}' \
  "$QC/relatedness.genome" > "$QC/related_pairs_pi_hat_gt_0.1875.txt"

# The removal list is selected after reviewing the related pairs. Apply it to
# the full QC dataset, not to the LD-pruned marker subset.
if [[ -s "$LISTS/related_remove.txt" ]]; then
  plink \
    --bfile "$DATA/individual_qc" \
    --remove "$LISTS/related_remove.txt" \
    --make-bed \
    --out "$DATA/final_unrelated_qc"
else
  echo "Missing $LISTS/related_remove.txt" >&2
  exit 1
fi

# Generate PCA covariates from unrelated, LD-pruned participants.
plink \
  --bfile "$DATA/ld_pruned" \
  --remove "$LISTS/related_remove.txt" \
  --pca 20 \
  --out "$QC/pca"

echo "Genotype quality control completed"
