#!/usr/bin/env bash

#SBATCH --job-name=Figure6CD
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=Figure6CD_%j.out
#SBATCH --error=Figure6CD_%j.err

set -euo pipefail

if [ "$#" -ne 4 ]; then
  echo "Usage:"
  echo "  sbatch $0 IKAROS_CON.bw IKAROS_IK1.bw ERG_CON.bw ERG_IK1.bw"
  exit 1
fi


IKAROS_CON_BW="$(realpath "$1")"
IKAROS_IK1_BW="$(realpath "$2")"
ERG_CON_BW="$(realpath "$3")"
ERG_IK1_BW="$(realpath "$4")"

PROJECT_DIR="$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)"
cd "${PROJECT_DIR}"

REGION_DIR="${PROJECT_DIR}/data/figure6/regions"
OUTDIR="${PROJECT_DIR}/output/figure6"
MATRIX_DIR="${OUTDIR}/matrix"
SOURCE_DIR="${OUTDIR}/source_data"
DERIVED_TRACK_DIR="${OUTDIR}/derived_tracks"

mkdir -p \
  "${MATRIX_DIR}" \
  "${SOURCE_DIR}" \
  "${DERIVED_TRACK_DIR}"

H3K27AC_CON_BW="${PROJECT_DIR}/data/figure6/tracks/H3K27ac_CON.rpkm.bw"
H3K27AC_IK1_BW="${PROJECT_DIR}/data/figure6/tracks/H3K27ac_IK1.rpkm.bw"

ATAC_CON_BW="${PROJECT_DIR}/data/figure3/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw"
ATAC_IK1_BW="${PROJECT_DIR}/data/figure3/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw"

H3K27ME3_CON_BW="${PROJECT_DIR}/data/figure6/tracks/histone_marks/H3K27me3_CON.rpkm.bw"
H3K27ME3_IK1_BW="${PROJECT_DIR}/data/figure6/tracks/histone_marks/H3K27me3_IK1.rpkm.bw"

H3K9ME3_CON_RAW="${PROJECT_DIR}/data/figure6/tracks/histone_marks/H3K9me3_CON.bw"
H3K9ME3_IK1_RAW="${PROJECT_DIR}/data/figure6/tracks/histone_marks/H3K9me3_IK1.bw"

H3K9ME3_CON_DISPLAY="${DERIVED_TRACK_DIR}/H3K9me3_CON.display_x100.bw"
H3K9ME3_IK1_DISPLAY="${DERIVED_TRACK_DIR}/H3K9me3_IK1.display_x100.bw"

MATRIX_OUT="${MATRIX_DIR}/Figure6CD_matrix.mat.gz"
SORTED_REGIONS="${SOURCE_DIR}/Figure6CD_sorted_regions.bed"
PROFILE_VALUES="${SOURCE_DIR}/Figure6D_profile_values.tsv"
PROFILE_PREVIEW="${OUTDIR}/Figure6D_deepTools_profile_preview.pdf"

for program in \
  bigwigCompare \
  computeMatrix \
  computeMatrixOperations \
  plotHeatmap \
  plotProfile
do
  command -v "${program}" >/dev/null 2>&1 || {
    echo "ERROR: ${program} not found in PATH." >&2
    exit 1
  }
done

for required_file in \
  "${H3K27AC_CON_BW}" \
  "${H3K27AC_IK1_BW}" \
  "${ATAC_CON_BW}" \
  "${ATAC_IK1_BW}" \
  "${H3K27ME3_CON_BW}" \
  "${H3K27ME3_IK1_BW}" \
  "${H3K9ME3_CON_RAW}" \
  "${H3K9ME3_IK1_RAW}" \
  "${IKAROS_CON_BW}" \
  "${IKAROS_IK1_BW}" \
  "${ERG_CON_BW}" \
  "${ERG_IK1_BW}" \
  "${REGION_DIR}/H3K27ac_up_centered.bed" \
  "${REGION_DIR}/H3K27ac_down_centered.bed" \
  "${REGION_DIR}/H3K27me3_up_centered.bed" \
  "${REGION_DIR}/H3K27me3_down_centered.bed" \
  "${REGION_DIR}/H3K9me3_up_centered.bed" \
  "${REGION_DIR}/H3K9me3_down_centered.bed"
do
  if [ ! -f "${required_file}" ]; then
    echo "ERROR: Missing required file: ${required_file}" >&2
    exit 1
  fi
done

echo "Creating H3K9me3 display tracks scaled 100-fold..."

bigwigCompare \
  --bigwig1 "${H3K9ME3_CON_RAW}" \
  --bigwig2 "${H3K9ME3_CON_RAW}" \
  --operation first \
  --scaleFactors 100:1 \
  --binSize 10 \
  --numberOfProcessors "${SLURM_CPUS_PER_TASK}" \
  --outFileName "${H3K9ME3_CON_DISPLAY}"

bigwigCompare \
  --bigwig1 "${H3K9ME3_IK1_RAW}" \
  --bigwig2 "${H3K9ME3_IK1_RAW}" \
  --operation first \
  --scaleFactors 100:1 \
  --binSize 10 \
  --numberOfProcessors "${SLURM_CPUS_PER_TASK}" \
  --outFileName "${H3K9ME3_IK1_DISPLAY}"

echo "Building Figure 5C/D matrix..."

computeMatrix reference-point \
  -S \
  "${ATAC_CON_BW}" \
  "${ATAC_IK1_BW}" \
  "${H3K27AC_CON_BW}" \
  "${H3K27AC_IK1_BW}" \
  "${H3K27ME3_CON_BW}" \
  "${H3K27ME3_IK1_BW}" \
  "${H3K9ME3_CON_DISPLAY}" \
  "${H3K9ME3_IK1_DISPLAY}" \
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
  ATAC_CON ATAC_IK1 \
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
  --numberOfProcessors "${SLURM_CPUS_PER_TASK}" \
  --outFileName "${MATRIX_OUT}" \
  --outFileSortedRegions "${SORTED_REGIONS}"

echo "Generating aggregate-profile source data..."

plotProfile \
  -m "${MATRIX_OUT}" \
  --outFileNameData "${PROFILE_VALUES}" \
  --outFileName "${PROFILE_PREVIEW}" \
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
  ERG_CON ERG_IK1

echo "Generating Figure 5C heatmap..."

bash "${PROJECT_DIR}/code/figure6/04_plot_Figure6C_heatmap.sh"

echo "Figure 5C/D deepTools processing completed."
echo "Matrix: ${MATRIX_OUT}"
echo "Heatmap: ${OUTDIR}/Figure6C_histone_ATAC_IKAROS_ERG_heatmap.pdf"
echo "Profile data: ${PROFILE_VALUES}"
