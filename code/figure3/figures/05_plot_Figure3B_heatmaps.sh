#!/usr/bin/env bash
set -euo pipefail

MATRIX="output/figure3/signal/Figure3B_signal_matrix.gz"
OUT="output/figure3/figures"
TMP="output/figure3/signal"

mkdir -p "$OUT" "$TMP"

command -v computeMatrixOperations >/dev/null
command -v plotHeatmap >/dev/null

computeMatrixOperations subset \
  -m "$MATRIX" \
  --samples "IKAROS Control" "IKAROS IK1" \
  -o "$TMP/Figure3B_IKAROS_matrix.gz"

computeMatrixOperations subset \
  -m "$MATRIX" \
  --samples "ERG Control" "ERG IK1" \
  -o "$TMP/Figure3B_ERG_matrix.gz"

computeMatrixOperations subset \
  -m "$MATRIX" \
  --samples "ATAC Control" "ATAC IK1" \
  -o "$TMP/Figure3B_ATAC_matrix.gz"

plotHeatmap \
  -m "$TMP/Figure3B_IKAROS_matrix.gz" \
  -out "$OUT/Figure3B_IKAROS_heatmap.pdf" \
  --colorMap RdBu_r \
  --zMin 0 \
  --zMax 25 \
  --sortRegions no \
  --whatToShow "heatmap and colorbar" \
  --samplesLabel "CON" "IK1" \
  --regionsLabel "C1" "C2" "C3" "C4" "C5" "C6" \
  --refPointLabel "center" \
  --heatmapHeight 12 \
  --heatmapWidth 2.2 \
  --dpi 300

plotHeatmap \
  -m "$TMP/Figure3B_ERG_matrix.gz" \
  -out "$OUT/Figure3B_ERG_heatmap.pdf" \
  --colorMap RdBu_r \
  --zMin 0 \
  --zMax 50 \
  --sortRegions no \
  --whatToShow "heatmap and colorbar" \
  --samplesLabel "CON" "IK1" \
  --regionsLabel "" "" "" "" "" "" \
  --refPointLabel "center" \
  --heatmapHeight 12 \
  --heatmapWidth 2.2 \
  --dpi 300

plotHeatmap \
  -m "$TMP/Figure3B_ATAC_matrix.gz" \
  -out "$OUT/Figure3B_ATAC_heatmap.pdf" \
  --colorMap RdBu_r \
  --zMin 0 \
  --zMax 100 \
  --sortRegions no \
  --whatToShow "heatmap and colorbar" \
  --samplesLabel "CON" "IK1" \
  --regionsLabel "" "" "" "" "" "" \
  --refPointLabel "center" \
  --heatmapHeight 12 \
  --heatmapWidth 2.2 \
  --dpi 300

echo "Wrote Figure 3B assay heatmaps."
