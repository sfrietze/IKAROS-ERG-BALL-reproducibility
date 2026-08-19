#!/usr/bin/env bash
set -euo pipefail

MATRIX="output/figure3/signal/Figure3B_signal_matrix.gz"
OUT="output/figure3/figures"

mkdir -p "$OUT"

command -v plotHeatmap >/dev/null || {
    echo "ERROR: plotHeatmap not found in PATH" >&2
    exit 1
}

[[ -s "$MATRIX" ]] || {
    echo "ERROR: missing matrix: $MATRIX" >&2
    exit 1
}

plotHeatmap \
    -m "$MATRIX" \
    --outFileSortedRegions "$OUT/Figure3B_heatmap_sorted_regions.bed" \
    -out "$OUT/Figure3B_signal_heatmap.pdf" \
    --outFileNameMatrix "$OUT/Figure3B_signal_heatmap_matrix.tsv" \
    --samplesLabel \
        "CON" "IK1" \
        "CON" "IK1" \
        "CON" "IK1" \
    --regionsLabel \
        "C1" "C2" "C3" "C4" "C5" "C6" \
    --colorMap RdBu_r \
    --zMin 0 0 0 0 0 0 \
    --zMax 25 25 50 50 100 100 \
    --sortRegions descend \
    --sortUsing mean \
    --whatToShow "heatmap and colorbar" \
    --heatmapHeight 12 \
    --heatmapWidth 8 \
    --xAxisLabel "distance to peak center (kb)" \
    --refPointLabel "0" \
    --dpi 300

echo "Wrote:"
echo "$OUT/Figure3B_signal_heatmap.pdf"
