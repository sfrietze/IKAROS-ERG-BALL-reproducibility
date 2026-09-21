#!/usr/bin/env bash
set -euo pipefail

OUT="output/figure4_chromatin/signal"
mkdir -p "$OUT"

command -v computeMatrix >/dev/null || {
    echo "ERROR: computeMatrix not found in PATH" >&2
    exit 1
}

REGIONS=(
  "output/figure4_chromatin/figure4b_peak_groups/IKAROS_CON_only.bed"
  "output/figure4_chromatin/figure4b_peak_groups/IKAROS_IK1_only.bed"
  "output/figure4_chromatin/figure4b_peak_groups/IKAROS_shared.bed"
  "output/figure4_chromatin/figure4b_peak_groups/ERG_CON_only.bed"
  "output/figure4_chromatin/figure4b_peak_groups/ERG_IK1_only.bed"
  "output/figure4_chromatin/figure4b_peak_groups/ERG_shared.bed"
)

BIGWIGS=(
  "data/figure4_chromatin/bigwig/MXP5_GFP_Ikaros.round2_merged.rpkm.bw"
  "data/figure4_chromatin/bigwig/MXP5_IK1_Ikaros_merged.rpkm.bw"
  "data/figure4_chromatin/bigwig/MXP5_GFP_ERG_merged.rpkm.bw"
  "data/figure4_chromatin/bigwig/MXP5_IK1_ERG_merged.rpkm.bw"
  "data/figure4_chromatin/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw"
  "data/figure4_chromatin/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw"
)

for f in "${REGIONS[@]}" "${BIGWIGS[@]}"; do
    [[ -s "$f" ]] || {
        echo "ERROR: missing input: $f" >&2
        exit 1
    }
done

echo "Figure 4B region counts:"
for f in "${REGIONS[@]}"; do
    printf "%-45s %s\n" "$(basename "$f")" "$(wc -l < "$f")"
done

computeMatrix reference-point \
  -S "${BIGWIGS[@]}" \
  -R "${REGIONS[@]}" \
  --referencePoint center \
  --beforeRegionStartLength 2500 \
  --afterRegionStartLength 2500 \
  --binSize 50 \
  --samplesLabel \
    "IKAROS Control" "IKAROS IK1" \
    "ERG Control" "ERG IK1" \
    "ATAC Control" "ATAC IK1" \
  --missingDataAsZero \
  --skipZeros \
  --numberOfProcessors "${SLURM_CPUS_PER_TASK:-4}" \
  -o "$OUT/Figure4B_signal_matrix.gz"

plotProfile \
  -m "$OUT/Figure4B_signal_matrix.gz" \
  -out "$OUT/Figure4B_profile_deeptools.pdf" \
  --outFileNameData "$OUT/Figure4B_profile_values.tsv" \
  --samplesLabel \
    "IKAROS Control" "IKAROS IK1" \
    "ERG Control" "ERG IK1" \
    "ATAC Control" "ATAC IK1" \
  --regionsLabel \
    "C1" "C2" "C3" "C4" "C5" "C6" \
  --perGroup

echo "DONE"
