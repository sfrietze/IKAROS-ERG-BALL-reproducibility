#!/bin/bash
#SBATCH --job-name=IKAROS_rev1
#SBATCH --partition=bluemoon
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/Figure4F_IKAROS_profiles_%j.out
#SBATCH --error=logs/Figure4F_IKAROS_profiles_%j.err

set -eo pipefail

cd ~/projects/BALL/ms_repo/ms_repo_rebuild

# ------------------------------------------------------------
# Activate deepTools
# conda activation is incompatible with bash nounset (-u)
# ------------------------------------------------------------
source ~/miniconda3/etc/profile.d/conda.sh
conda activate deepToolsEnv2

set -u

echo "========================================"
echo "Reviewer Minor Comment 1"
echo "IKAROS motifs in ATAC-closed regions"
echo "========================================"
echo "Host: $(hostname)"
echo "Date: $(date)"
echo "computeMatrix: $(which computeMatrix)"
echo "plotProfile:   $(which plotProfile)"
echo

REGIONS="output/figure4_chromatin/motif_accessibility/IKAROS_sites_in_ATAC_closed.bed"

echo "Region set:"
echo "${REGIONS}"
echo "Number of IKAROS motifs:"
wc -l "${REGIONS}"
echo

# ============================================================
# 1. IKAROS ChIP-seq
#    Biological replicates shown separately
# ============================================================

echo "Computing IKAROS ChIP-seq matrix..."

computeMatrix reference-point \
    --referencePoint center \
    -R "${REGIONS}" \
    -S \
      data/supplemental_figure3/bigwig/IKAROS_CON_rep1.FE.bw \
      data/supplemental_figure3/bigwig/IKAROS_CON_rep2.FE.bw \
      data/supplemental_figure3/bigwig/IKAROS_IK1_rep1.FE.bw \
      data/supplemental_figure3/bigwig/IKAROS_IK1_rep2.FE.bw \
    -b 1000 \
    -a 1000 \
    --binSize 20 \
    --missingDataAsZero \
    -p 8 \
    -o output/figure4_chromatin/motif_accessibility/IKAROS_ChIP_at_ATAC_closed_motifs.mat.gz     --outFileNameMatrix output/figure4_chromatin/motif_accessibility/IKAROS_ChIP_at_ATAC_closed_motifs.tsv

echo "Plotting IKAROS ChIP-seq profile..."

plotProfile \
    -m output/figure4_chromatin/motif_accessibility/IKAROS_ChIP_at_ATAC_closed_motifs.mat.gz \
    -out output/figure4_chromatin/motif_accessibility/IKAROS_ChIP_at_ATAC_closed_motifs.pdf \
    --perGroup \
    --plotType lines \
    --samplesLabel \
      "CON rep1" \
      "CON rep2" \
      "IK1 rep1" \
      "IK1 rep2" \
    --refPointLabel "IKAROS motif" \
    -y "IKAROS ChIP enrichment"

# ============================================================
# 2. MXP5 ATAC-seq
#    Same exact 1,364 IKAROS motif sites
# ============================================================

echo
echo "Computing MXP5 ATAC-seq matrix..."

computeMatrix reference-point \
    --referencePoint center \
    -R "${REGIONS}" \
    -S \
      data/atac/corrected_bigwigs/MXP5_CON_merged_corrected.bw \
      data/atac/corrected_bigwigs/MXP5_IK1_merged_corrected.bw \
    -b 1000 \
    -a 1000 \
    --binSize 20 \
    --missingDataAsZero \
    -p 8 \
    -o output/figure4_chromatin/motif_accessibility/MXP5_ATAC_at_ATAC_closed_IKAROS_motifs.mat.gz     --outFileNameMatrix output/figure4_chromatin/motif_accessibility/MXP5_ATAC_at_ATAC_closed_IKAROS_motifs.tsv

echo "Plotting MXP5 ATAC-seq profile..."

plotProfile \
    -m output/figure4_chromatin/motif_accessibility/MXP5_ATAC_at_ATAC_closed_IKAROS_motifs.mat.gz \
    -out output/figure4_chromatin/motif_accessibility/MXP5_ATAC_at_ATAC_closed_IKAROS_motifs.pdf \
    --perGroup \
    --plotType lines \
    --samplesLabel \
      "CON" \
      "IK1" \
    --refPointLabel "IKAROS motif" \
    -y "ATAC signal"

echo
echo "========================================"
echo "DONE"
echo "========================================"
ls -lh output/figure4_chromatin/motif_accessibility/*.pdf
date
