#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

MATRIX_FILE="${PROJECT_DIR}/output/figure6/matrix/Figure6CD_matrix.mat.gz"
OUTPUT_FILE="${PROJECT_DIR}/output/figure6/Figure6C_histone_ATAC_IKAROS_ERG_heatmap.pdf"

command -v plotHeatmap >/dev/null 2>&1 || {
  echo "ERROR: plotHeatmap not found in PATH." >&2
  exit 1
}

if [ ! -f "${MATRIX_FILE}" ]; then
  echo "ERROR: Matrix not found: ${MATRIX_FILE}" >&2
  exit 1
fi

plotHeatmap \
  -m "${MATRIX_FILE}" \
  -out "${OUTPUT_FILE}" \
  --whatToShow "heatmap and colorbar" \
  --colorMap RdBu_r \
  --regionsLabel \
  H3K27ac_up H3K27ac_down \
  H3K27me3_up H3K27me3_down \
  H3K9me3_up H3K9me3_down \
  --samplesLabel \
  ATAC_CON ATAC_IK1 \
  H3K27ac_CON H3K27ac_IK1 \
  H3K27me3_CON H3K27me3_IK1 \
  H3K9me3_CON H3K9me3_IK1 \
  IKZF1_CON IKZF1_IK1 \
  ERG_CON ERG_IK1 \
  --refPointLabel "peak center" \
  --heatmapHeight 12 \
  --heatmapWidth 12 \
  --zMin \
  0 0 \
  0 0 \
  0 0 \
  0 0 \
  0 0 \
  0 0 \
  --zMax \
  30 30 \
  30 30 \
  50 50 \
  40 40 \
  15 15 \
  15 15

echo "Heatmap written to: ${OUTPUT_FILE}"
