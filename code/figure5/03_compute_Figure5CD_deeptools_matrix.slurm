#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 4 ]; then
  echo "Usage:"
  echo "  $0 IKAROS_CON.bw IKAROS_IK1.bw ERG_CON.bw ERG_IK1.bw"
  echo
  echo "The final processed matrix used for Figure 5C/D is included at:"
  echo "  output/figure5/matrix/Figure5CD_matrix.mat.gz"
  exit 1
fi

IKAROS_CON_BW="$1"
IKAROS_IK1_BW="$2"
ERG_CON_BW="$3"
ERG_IK1_BW="$4"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

REGION_DIR="${PROJECT_DIR}/data/figure5/regions"
OUTDIR="${PROJECT_DIR}/output/figure5"
MATRIX_DIR="${OUTDIR}/matrix"
SOURCE_DIR="${OUTDIR}/source_data"

mkdir -p "${MATRIX_DIR}" "${SOURCE_DIR}"

MATRIX_OUT="${MATRIX_DIR}/Figure5CD_matrix.mat.gz"
SORTED_REGIONS="${SOURCE_DIR}/Figure5CD_sorted_regions.bed"

command -v computeMatrix >/dev/null 2>&1 || {
  echo "ERROR: computeMatrix not found in PATH." >&2
  exit 1
}

command -v plotProfile >/dev/null 2>&1 || {
  echo "ERROR: plotProfile not found in PATH." >&2
  exit 1
}

computeMatrix reference-point \
  -S \
  "${PROJECT_DIR}/data/figure6/tracks/H3K27ac_CON.rpkm.bw" \
  "${PROJECT_DIR}/data/figure6/tracks/H3K27ac_IK1.rpkm.bw" \
  "${PROJECT_DIR}/data/figure6/tracks/histone_marks/H3K27me3_CON.rpkm.bw" \
  "${PROJECT_DIR}/data/figure6/tracks/histone_marks/H3K27me3_IK1.rpkm.bw" \
  "${PROJECT_DIR}/data/figure6/tracks/histone_marks/H3K9me3_CON.bw" \
  "${PROJECT_DIR}/data/figure6/tracks/histone_marks/H3K9me3_IK1.bw" \
  "${IKAROS_CON_BW}" \
  "${IKAROS_IK1_BW}" \
  "${ERG_CON_BW}" \
  "${ERG_IK1_BW}" \
  -R \
  "${REGION_DIR}/H3K27ac_up_centered.bed" \
  "${REGION_DIR}/H3K27ac_down_centered.bed" \
  "${REGION_DIR}/H3K27me3_up_centered.bed" \
  "${REGION_DIR}/H3K27me3_down_centered.bed" \
  "${REGION_DIR}/H3K9me3_up_centered.bed" \
  "${REGION_DIR}/H3K9me3_down_centered.bed" \
  --samplesLabel \
  H3K27ac_CON H3K27ac_IK1 \
  H3K27me3_CON H3K27me3_IK1 \
  H3K9me3_CON H3K9me3_IK1 \
  IKZF1_CON IKZF1_IK1 \
  ERG_CON ERG_IK1 \
  --missingDataAsZero \
  --skipZeros \
  --sortRegions no \
  --averageTypeBins mean \
  --binSize 50 \
  --beforeRegionStartLength 2500 \
  --afterRegionStartLength 2500 \
  --numberOfProcessors 8 \
  --outFileName "${MATRIX_OUT}" \
  --outFileSortedRegions "${SORTED_REGIONS}"

plotProfile \
  -m "${MATRIX_OUT}" \
  --outFileNameData "${SOURCE_DIR}/Figure5D_profile_values.tsv" \
  --outFileName /dev/null \
  --regionsLabel \
  H3K27ac_up H3K27ac_down \
  H3K27me3_up H3K27me3_down \
  H3K9me3_up H3K9me3_down \
  --samplesLabel \
  H3K27ac_CON H3K27ac_IK1 \
  H3K27me3_CON H3K27me3_IK1 \
  H3K9me3_CON H3K9me3_IK1 \
  IKZF1_CON IKZF1_IK1 \
  ERG_CON ERG_IK1
