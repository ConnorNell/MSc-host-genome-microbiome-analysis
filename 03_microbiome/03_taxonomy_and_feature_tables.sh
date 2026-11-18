#!/bin/bash
#SBATCH --job-name=qiime2_taxonomy
#SBATCH --output=qiime2_taxonomy_%j.log
#SBATCH --error=qiime2_taxonomy_%j.err
#SBATCH --time=12:00:00
#SBATCH --mem=128G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8

# Assign Greengenes2 taxonomy, apply the study feature filters, collapse the
# table to genus and species level, and export count tables.

set -euo pipefail

module load anaconda3
source /software/common/anaconda3/2024.10/etc/profile.d/conda.sh
conda activate qiime2-amplicon-2026.1

TABLE=${1:-pre_merge/merged_table_noanti_filtered.qza}
REP_SEQS=${2:-pre_merge/merged_rep_seqs_noanti_filtered.qza}
METADATA=${3:-metadata/merged_metadata_final.tsv}
CLASSIFIER=${4:-reference/2024.09.backbone.full-length.nb.sklearn-1.4.2.qza}
OUT_DIR=${5:-taxonomy}

mkdir -p "$OUT_DIR/export_species" "$OUT_DIR/export_genus"

qiime feature-classifier classify-sklearn \
  --i-classifier "$CLASSIFIER" \
  --i-reads "$REP_SEQS" \
  --o-classification "$OUT_DIR/taxonomy_greengenes2.qza"

qiime taxa barplot \
  --i-table "$TABLE" \
  --i-taxonomy "$OUT_DIR/taxonomy_greengenes2.qza" \
  --m-metadata-file "$METADATA" \
  --o-visualization "$OUT_DIR/taxa_barplot.qzv"

qiime feature-table filter-features \
  --i-table "$TABLE" \
  --p-min-samples 10 \
  --o-filtered-table "$OUT_DIR/table_min_samples_10.qza"

qiime feature-table filter-features \
  --i-table "$OUT_DIR/table_min_samples_10.qza" \
  --p-min-frequency 25 \
  --o-filtered-table "$OUT_DIR/table_min_samples_10_min_frequency_25.qza"

qiime taxa collapse \
  --i-table "$OUT_DIR/table_min_samples_10_min_frequency_25.qza" \
  --i-taxonomy "$OUT_DIR/taxonomy_greengenes2.qza" \
  --p-level 7 \
  --o-collapsed-table "$OUT_DIR/feature_table_species_l7.qza"

qiime taxa collapse \
  --i-table "$OUT_DIR/table_min_samples_10_min_frequency_25.qza" \
  --i-taxonomy "$OUT_DIR/taxonomy_greengenes2.qza" \
  --p-level 6 \
  --o-collapsed-table "$OUT_DIR/feature_table_genus_l6.qza"

qiime tools export \
  --input-path "$OUT_DIR/feature_table_species_l7.qza" \
  --output-path "$OUT_DIR/export_species"

biom convert \
  -i "$OUT_DIR/export_species/feature-table.biom" \
  -o "$OUT_DIR/export_species/feature_table_species_l7.tsv" \
  --to-tsv

qiime tools export \
  --input-path "$OUT_DIR/feature_table_genus_l6.qza" \
  --output-path "$OUT_DIR/export_genus"

biom convert \
  -i "$OUT_DIR/export_genus/feature-table.biom" \
  -o "$OUT_DIR/export_genus/feature_table_genus_l6.tsv" \
  --to-tsv

echo "Taxonomic processing completed"
