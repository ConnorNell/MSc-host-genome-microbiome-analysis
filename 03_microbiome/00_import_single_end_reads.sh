#!/bin/bash
#SBATCH --job-name=qiime2_import
#SBATCH --output=qiime2_import_%j.log
#SBATCH --error=qiime2_import_%j.err
#SBATCH --time=12:00:00
#SBATCH --mem=32G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8

# Import single-end FASTQ files from a QIIME 2 manifest and summarise the
# demultiplexed reads. Run within an individual sequencing-batch directory.

set -euo pipefail

module load anaconda3
source /software/common/anaconda3/2024.10/etc/profile.d/conda.sh
conda activate qiime2-amplicon-2026.1

MANIFEST=${1:-metadata/manifest.tsv}
OUTPUT_DIR=${2:-qiime}

mkdir -p "$OUTPUT_DIR"

qiime tools import \
  --type 'SampleData[SequencesWithQuality]' \
  --input-path "$MANIFEST" \
  --output-path "$OUTPUT_DIR/demux.qza" \
  --input-format SingleEndFastqManifestPhred33V2

qiime demux summarize \
  --i-data "$OUTPUT_DIR/demux.qza" \
  --o-visualization "$OUTPUT_DIR/demux.qzv"

echo "Sequence import completed"
