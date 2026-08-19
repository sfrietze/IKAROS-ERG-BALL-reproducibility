#!/usr/bin/env bash
set -euo pipefail

# Run from anywhere; determine repository root from this script's location.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# Requires deepTools (plotHeatmap) to be available in the active environment.
command -v plotHeatmap >/dev/null 2>&1 || {
    echo "ERROR: plotHeatmap not found in PATH. Activate/install deepTools first." >&2
    exit 1
}

plotHeatmap \
  -m "${PROJECT_DIR}/output/figure5/matrix/Figure5CD_matrix.mat.gz" \
  -out "${PROJECT_DIR}/output/figure5/Figure5C_histone_IKAROS_ERG_heatmap.pdf" \
  --whatToShow 'heatmap and colorbar' \
  --colorMap RdBu_r \
  --regionsLabel \
    H3K27ac_up H3K27ac_down \
    H3K27me3_up H3K27me3_down \
    H3K9me3_up H3K9me3_down \
  --samplesLabel \
    H3K27ac_CON H3K27ac_IK1 \
    H3K27me3_CON H3K27me3_IK1 \
    H3K9me3_CON H3K9me3_IK1 \
    IKZF1_CON IKZF1_IK1 \
    ERG_CON ERG_IK1 \
  --refPointLabel "peak center" \
  --heatmapHeight 12 \
  --heatmapWidth 10 \
  --zMin 0 0 0 0 0 0 0 0 0 0 \
  --zMax 30 30 50 50 40 40 15 15 15 15
