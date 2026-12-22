#!/bin/bash

# Name of analysis: Full-length 16S rRNA gene sequence processing
# Data needed:
#   manifest.tsv
#   metadata.tsv
#   demultiplexed_sequences.qza
#   retained_samples.tsv
#   antibiotic_exclusions.tsv
#   classifier.qza
#   rooted_tree.qza

set -euo pipefail

# Step 1: Import single-end sequence reads
qiime tools import \
  --type 'SampleData[SequencesWithQuality]' \
  --input-path manifest.tsv \
  --output-path demultiplexed_sequences.qza \
  --input-format SingleEndFastqManifestPhred33V2

# Step 2: Denoise PacBio circular consensus sequences
qiime dada2 denoise-ccs \
  --i-demultiplexed-seqs demultiplexed_sequences.qza \
  --p-front "AGRGTTYGATYMTGGCTCAG" \
  --p-adapter "RGYTACCTTGTTACGACTT" \
  --p-min-len 1000 \
  --p-max-len 1600 \
  --p-pooling-method pseudo \
  --p-n-threads 4 \
  --o-representative-sequences representative_sequences.qza \
  --o-table feature_table.qza \
  --o-denoising-stats denoising_statistics.qza \
  --o-base-transition-stats base_transition_statistics.qza

# Step 3: Retain eligible participant samples
qiime feature-table filter-samples \
  --i-table feature_table.qza \
  --m-metadata-file retained_samples.tsv \
  --p-include-ids \
  --o-filtered-table eligible_feature_table.qza

# Step 4: Remove participants reporting recent antibiotic use
qiime feature-table filter-samples \
  --i-table eligible_feature_table.qza \
  --m-metadata-file antibiotic_exclusions.tsv \
  --p-exclude-ids \
  --o-filtered-table no_antibiotic_feature_table.qza

# Step 5: Exclude samples with fewer than 2,500 reads
qiime feature-table filter-samples \
  --i-table no_antibiotic_feature_table.qza \
  --p-min-frequency 2500 \
  --o-filtered-table filtered_feature_table.qza

# Step 6: Assign taxonomy using the full-length classifier
qiime feature-classifier classify-sklearn \
  --i-classifier classifier.qza \
  --i-reads representative_sequences.qza \
  --p-confidence 0.7 \
  --o-classification taxonomy.qza

# Step 7: Retain features observed in at least 10 samples and at least 25 times
qiime feature-table filter-features \
  --i-table filtered_feature_table.qza \
  --p-min-samples 10 \
  --p-min-frequency 25 \
  --o-filtered-table analysis_feature_table.qza

# Step 8: Collapse the table to genus and species levels
qiime taxa collapse \
  --i-table analysis_feature_table.qza \
  --i-taxonomy taxonomy.qza \
  --p-level 6 \
  --o-collapsed-table genus_table.qza

qiime taxa collapse \
  --i-table analysis_feature_table.qza \
  --i-taxonomy taxonomy.qza \
  --p-level 7 \
  --o-collapsed-table species_table.qza

# Step 9: Rarefy the feature table and calculate diversity measures
qiime diversity core-metrics-phylogenetic \
  --i-phylogeny rooted_tree.qza \
  --i-table analysis_feature_table.qza \
  --p-sampling-depth 2500 \
  --m-metadata-file metadata.tsv \
  --output-dir diversity_results

qiime diversity alpha \
  --i-table diversity_results/rarefied_table.qza \
  --p-metric simpson \
  --o-alpha-diversity diversity_results/simpson_vector.qza

