#!/bin/bash
#SBATCH --job-name=qiime2_updated
#SBATCH --output=updated_%j.log
#SBATCH --error=updated_%j.err
#SBATCH --time=48:00:00
#SBATCH --mem=32G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8

# Denoise PacBio full-length 16S rRNA gene reads using DADA2 denoise-ccs.
# Run from a sequencing-batch directory containing qiime/demux.qza and
# metadata/metadata.tsv. The outputs are written to updated_filtering/.

echo "Job started $(date)"

mkdir -p updated_filtering

module load anaconda3
source /software/common/anaconda3/2024.10/etc/profile.d/conda.sh
conda activate qiime2-amplicon-2026.1

# Denoise the demultiplexed CCS reads.
qiime dada2 denoise-ccs \
  --i-demultiplexed-seqs qiime/demux.qza \
  --p-front "AGRGTTYGATYMTGGCTCAG" \
  --p-adapter "RGYTACCTTGTTACGACTT" \
  --p-min-len 1000 \
  --p-max-len 1600 \
  --p-pooling-method pseudo \
  --p-n-threads 4 \
  --o-representative-sequences updated_filtering/rep-seqs.qza \
  --o-table updated_filtering/table.qza \
  --o-denoising-stats updated_filtering/denoising-stats.qza \
  --o-base-transition-stats updated_filtering/base-transition-stats.qza

# Generate visual summaries of the denoising outputs.
qiime metadata tabulate \
  --m-input-file updated_filtering/denoising-stats.qza \
  --o-visualization updated_filtering/denoising-stats.qzv

qiime feature-table summarize \
  --i-table updated_filtering/table.qza \
  --o-visualization updated_filtering/table.qzv \
  --m-sample-metadata-file metadata/metadata.tsv

qiime feature-table tabulate-seqs \
  --i-data updated_filtering/rep-seqs.qza \
  --o-visualization updated_filtering/rep-seqs.qzv

echo "Job completed $(date)"
