#!/bin/bash
#SBATCH --job-name=reference_alignment
#SBATCH --output=reference_alignment_%j.out
#SBATCH --error=reference_alignment_%j.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G

# Run the HRC/1000 Genomes reference-alignment checker before imputation.
# Usage: bash 01_reference_alignment_check.sh input.bim input.frq \
#        reference.legend.gz HRC-1000G-check-bim.pl

set -euo pipefail

BIM_FILE=${1:?"Provide the BIM file"}
FRQ_FILE=${2:?"Provide the allele-frequency file"}
LEGEND_FILE=${3:?"Provide the 1000 Genomes legend file"}
CHECK_SCRIPT=${4:?"Provide HRC-1000G-check-bim.pl"}

perl "$CHECK_SCRIPT" \
  -b "$BIM_FILE" \
  -f "$FRQ_FILE" \
  -r "$LEGEND_FILE" \
  -g -p ALL
