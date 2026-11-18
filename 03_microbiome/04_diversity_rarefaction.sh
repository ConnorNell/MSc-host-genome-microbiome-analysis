#!/bin/bash
#SBATCH --job-name=qiime2_diversity
#SBATCH --output=qiime2_diversity_%j.log
#SBATCH --error=qiime2_diversity_%j.err
#SBATCH --time=24:00:00
#SBATCH --mem=64G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8

# Generate the rarefied feature table and diversity artefacts used in the
# statistical analyses. The sampling depth used in the thesis was 2,500 reads.

set -euo pipefail

module load anaconda3
source /software/common/anaconda3/2024.10/etc/profile.d/conda.sh
conda activate qiime2-amplicon-2026.1

TABLE=${1:?"Provide the filtered feature table (.qza)"}
ROOTED_TREE=${2:?"Provide the rooted phylogenetic tree (.qza)"}
METADATA=${3:?"Provide the metadata file"}
OUT_DIR=${4:-core-metrics-2500}
DEPTH=2500
MAX_RAREFACTION_DEPTH=${5:-}

mkdir -p "$OUT_DIR"

qiime diversity core-metrics-phylogenetic \
  --i-phylogeny "$ROOTED_TREE" \
  --i-table "$TABLE" \
  --p-sampling-depth "$DEPTH" \
  --m-metadata-file "$METADATA" \
  --output-dir "$OUT_DIR"

# Simpson diversity was generated separately because it is not included among
# the default core-metrics outputs.
qiime diversity alpha \
  --i-table "$OUT_DIR/rarefied_table.qza" \
  --p-metric simpson \
  --o-alpha-diversity "$OUT_DIR/simpson_vector.qza"

if [[ -n "$MAX_RAREFACTION_DEPTH" ]]; then
  qiime diversity alpha-rarefaction \
    --i-table "$TABLE" \
    --i-phylogeny "$ROOTED_TREE" \
    --p-max-depth "$MAX_RAREFACTION_DEPTH" \
    --m-metadata-file "$METADATA" \
    --o-visualization "$OUT_DIR/alpha-rarefaction.qzv"
fi

echo "Diversity processing completed at a sampling depth of $DEPTH reads"
