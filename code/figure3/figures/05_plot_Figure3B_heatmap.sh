#!/usr/bin/env bash
set -euo pipefail

MATRIX="output/figure3/signal/Figure3B_signal_matrix.gz"
OUTDIR="output/figure3/figures"

mkdir -p "$OUTDIR"

command -v plotHeatmap >/dev/null || {
    echo "ERROR: plotHeatmap not found in PATH" >&2
    exit 1
}

plotHeatmap \
  -m "$MATRIX" \
  -out "$OUTDIR/Figure3B_signal_heatmap.pdf" \
  --colorMap RdBu_r \
  --refPointLabel "center" \
  --whatToShow "heatmap and colorbar" \
  --zMin 0 \
  --zMax 25 25 50 50 100 100 \
  --sortRegions no \
  --samplesLabel \
    "IKAROS CON" "IKAROS IK1" \
    "ERG CON" "ERG IK1" \
    "ATAC CON" "ATAC IK1" \
  --regionsLabel \
    "C1" "C2" "C3" "C4" "C5" "C6" \
  --heatmapHeight 12 \
  --heatmapWidth 6 \
  --dpi 300

plotHeatmap \
  -m "$MATRIX" \
  -out "$OUTDIR/Figure3B_signal_heatmap.png" \
  --colorMap RdBu_r \
  --refPointLabel "center" \
  --whatToShow "heatmap and colorbar" \
  --zMin 0 \
  --zMax 25 25 50 50 100 100 \
  --sortRegions no \
  --samplesLabel \
    "IKAROS CON" "IKAROS IK1" \
    "ERG CON" "ERG IK1" \
    "ATAC CON" "ATAC IK1" \
  --regionsLabel \
    "C1" "C2" "C3" "C4" "C5" "C6" \
  --heatmapHeight 12 \
  --heatmapWidth 6 \
  --dpi 300
