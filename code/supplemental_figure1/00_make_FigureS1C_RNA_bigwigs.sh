#!/usr/bin/env bash
set -eo pipefail

BAMDIR="data/rna/bam"
MERGED="output/supplemental_figure1/rna_merged_bam"
OUT="data/supplemental_figure1/rna_bigwig"

mkdir -p "$MERGED" "$OUT"

make_track () {
    cell="$1"
    condition="$2"
    bam1="$3"
    bam2="$4"

    merged="${MERGED}/${cell}_${condition}.merged.bam"
    bw="${OUT}/${cell}_${condition}.RNA.reverse.rpkm.bw"

    echo "Merging ${cell} ${condition}"

    samtools merge -f -@ 4 \
        "$merged" \
        "$BAMDIR/$bam1" \
        "$BAMDIR/$bam2"

    samtools index -@ 4 "$merged"

    echo "Creating ${bw}"

    bamCoverage \
        --bam "$merged" \
        --outFileName "$bw" \
        --outFileFormat bigwig \
        --normalizeUsing RPKM \
        --filterRNAstrand reverse \
        --binSize 10 \
        --numberOfProcessors 4
}

make_track \
  MXP5 CON \
  MXP5_GFP_induced_rep1_MX2_S10_L002.Aligned.sortedByCoord.out.bam \
  MXP5_GFP_induced_rep2_MX6_S14_L002.Aligned.sortedByCoord.out.bam

make_track \
  MXP5 IK1 \
  MXP5_IK_induced_rep1_MX4_S12_L002.Aligned.sortedByCoord.out.bam \
  MXP5_IK_induced_rep2_MX8_S16_L002.Aligned.sortedByCoord.out.bam

make_track \
  PDX2 CON \
  PDX2_GFP_induced_rep1_SFE_ACAGTG_L002.Aligned.sortedByCoord.out.bam \
  PDX2_GFP_induced_rep2_SFM_GTCCGC_L002.Aligned.sortedByCoord.out.bam

make_track \
  PDX2 IK1 \
  PDX2_IK_induced_rep1_SFN_GTGAAA_L002.Aligned.sortedByCoord.out.bam \
  PDX2_IK_induced_rep2_SFF_GCCAAT_L002.Aligned.sortedByCoord.out.bam

echo
echo "Created:"
ls -lh "$OUT"/*.bw
