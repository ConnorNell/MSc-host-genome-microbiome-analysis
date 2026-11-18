#!/bin/bash
#SBATCH --job-name=filter_merge
#SBATCH --output=filter_merge1.log
#SBATCH --error=filter_merge.err
#SBATCH --time=72:00:00
#SBATCH --mem=128G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8

# Filter the 2025 and 2026 feature tables to the retained sample IDs,
# merge the sequencing batches, and remove participants reporting
# antibiotic use. Run from the project directory containing the
# 2025_microbiome, 2026_microbiome and merged_microbiome directories.

module load anaconda3
source /software/common/anaconda3/2024.10/etc/profile.d/conda.sh
conda activate qiime2-amplicon-2026.1

# -----------------------------
# STEP 1: Retain eligible 2025 samples
# -----------------------------

qiime feature-table filter-samples \
  --i-table 2025_microbiome/final/table_final.qza \
  --m-metadata-file 2025_microbiome/metadata/2025_unique_ids_nocontrols.tsv \
  --p-include-ids \
  --o-filtered-table merged_microbiome/pre_merge/2025/2025_premerge_table.qza

qiime feature-table summarize \
  --i-table merged_microbiome/pre_merge/2025/2025_premerge_table.qza \
  --o-visualization merged_microbiome/pre_merge/2025/2025_premerge_table.qzv

qiime feature-table filter-seqs \
  --i-data 2025_microbiome/final/rep_seqs_final.qza \
  --i-table merged_microbiome/pre_merge/2025/2025_premerge_table.qza \
  --o-filtered-data merged_microbiome/pre_merge/2025/2025_premerge_rep_seqs.qza

# -----------------------------
# STEP 1 continued: Retain eligible 2026 samples
# -----------------------------

qiime feature-table filter-samples \
  --i-table 2026_microbiome/final/table_final.qza \
  --m-metadata-file 2026_microbiome/metadata/2026_unique_ids_nocontrols.tsv \
  --p-include-ids \
  --o-filtered-table merged_microbiome/pre_merge/2026/2026_premerge_table.qza

qiime feature-table summarize \
  --i-table merged_microbiome/pre_merge/2026/2026_premerge_table.qza \
  --o-visualization merged_microbiome/pre_merge/2026/2026_premerge_table.qzv

qiime feature-table filter-seqs \
  --i-data 2026_microbiome/final/rep_seqs_final.qza \
  --i-table merged_microbiome/pre_merge/2026/2026_premerge_table.qza \
  --o-filtered-data merged_microbiome/pre_merge/2026/2026_premerge_rep_seqs.qza

# -----------------------------
# STEP 2: Merge sequencing batches
# -----------------------------

qiime feature-table merge \
  --i-tables merged_microbiome/pre_merge/2025/2025_premerge_table.qza \
  --i-tables merged_microbiome/pre_merge/2026/2026_premerge_table.qza \
  --o-merged-table merged_microbiome/pre_merge/merged_table.qza

qiime feature-table merge-seqs \
  --i-data merged_microbiome/pre_merge/2025/2025_premerge_rep_seqs.qza \
  --i-data merged_microbiome/pre_merge/2026/2026_premerge_rep_seqs.qza \
  --o-merged-data merged_microbiome/pre_merge/merged_rep_seqs.qza

qiime feature-table summarize \
  --i-table merged_microbiome/pre_merge/merged_table.qza \
  --o-visualization merged_microbiome/pre_merge/merged_table.qzv

# -----------------------------
# STEP 3: Remove antibiotic users
# -----------------------------

qiime feature-table filter-samples \
  --i-table merged_microbiome/pre_merge/merged_table.qza \
  --m-metadata-file merged_microbiome/metadata/antibiotic_exclude.tsv \
  --p-exclude-ids \
  --o-filtered-table merged_microbiome/pre_merge/merged_table_noanti.qza

qiime feature-table filter-seqs \
  --i-data merged_microbiome/pre_merge/merged_rep_seqs.qza \
  --i-table merged_microbiome/pre_merge/merged_table_noanti.qza \
  --o-filtered-data merged_microbiome/pre_merge/merged_rep_seqs_noanti.qza

# -----------------------------
# STEP 4: Exclude samples below 2,500 total reads
# -----------------------------

qiime feature-table filter-samples \
  --i-table merged_microbiome/pre_merge/merged_table_noanti.qza \
  --p-min-frequency 2500 \
  --o-filtered-table merged_microbiome/pre_merge/merged_table_noanti_filtered.qza

qiime feature-table filter-seqs \
  --i-data merged_microbiome/pre_merge/merged_rep_seqs_noanti.qza \
  --i-table merged_microbiome/pre_merge/merged_table_noanti_filtered.qza \
  --o-filtered-data merged_microbiome/pre_merge/merged_rep_seqs_noanti_filtered.qza

# -----------------------------
# STEP 5: Summarise the final table
# -----------------------------

qiime feature-table summarize \
  --i-table merged_microbiome/pre_merge/merged_table_noanti_filtered.qza \
  --o-visualization merged_microbiome/pre_merge/merged_table_noanti_filtered.qzv

echo "Pipeline completed successfully"
