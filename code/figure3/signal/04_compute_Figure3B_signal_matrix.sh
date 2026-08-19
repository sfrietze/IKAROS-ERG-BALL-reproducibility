#!/usr/bin/env bash
set -euo pipefail

OUT="output/figure3/signal"
mkdir -p "$OUT"

command -v computeMatrix >/dev/null || {
    echo "ERROR: computeMatrix not found in PATH" >&2
    exit 1
}

REGIONS=(
  "output/figure3/figure3b_peak_groups/IKAROS_CON_only.bed"
  "output/figure3/figure3b_peak_groups/IKAROS_IK1_only.bed"
  "output/figure3/figure3b_peak_groups/IKAROS_shared.bed"
  "output/figure3/figure3b_peak_groups/ERG_CON_only.bed"
  "output/figure3/figure3b_peak_groups/ERG_IK1_only.bed"
  "output/figure3/figure3b_peak_groups/ERG_shared.bed"
)

BIGWIGS=(
  "data/figure3/bigwig/MXP5_GFP_Ikaros.round2_merged.rpkm.bw"
  "data/figure3/bigwig/MXP5_IK1_Ikaros_merged.rpkm.bw"
  "data/figure3/bigwig/MXP5_GFP_ERG_merged.rpkm.bw"
  "data/figure3/bigwig/MXP5_IK1_ERG_merged.rpkm.bw"
  "data/figure3/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw"
  "data/figure3/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw"
)

for f in "${REGIONS[@]}" "${BIGWIGS[@]}"; do
    [[ -s "$f" ]] || {
        echo "ERROR: missing input: $f" >&2
        exit 1
    }
done

echo "Figure 3B region counts:"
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
  -o "$OUT/Figure3B_signal_matrix.gz"

plotProfile \
  -m "$OUT/Figure3B_signal_matrix.gz" \
  -out "$OUT/Figure3B_profile_deeptools.pdf" \
  --outFileNameData "$OUT/Figure3B_profile_values.tsv" \
  --samplesLabel \
    "IKAROS Control" "IKAROS IK1" \
    "ERG Control" "ERG IK1" \
    "ATAC Control" "ATAC IK1" \
  --regionsLabel \
    "C1" "C2" "C3" "C4" "C5" "C6" \
  --perGroup

echo "DONE"
