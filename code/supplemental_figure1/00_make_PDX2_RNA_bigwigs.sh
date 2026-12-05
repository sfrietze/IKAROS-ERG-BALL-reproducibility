#!/usr/bin/env bash
set -eo pipefail

BAMDIR="data/rna/bam"
MERGED="output/supplemental_figure1/rna_merged_bam"
OUT="data/supplemental_figure1/rna_bigwig"

mkdir -p "$MERGED" "$OUT"

make_track () {
    condition="$1"
    bam1="$2"
    bam2="$3"

    merged="${MERGED}/PDX2_${condition}.merged.bam"
    bw="${OUT}/PDX2_${condition}.RNA.reverse.rpkm.bw"

    if [[ ! -s "$merged" ]]; then
        echo "Merging PDX2 ${condition}"
        samtools merge -f -@ 4 \
            "$merged" \
            "$BAMDIR/$bam1" \
            "$BAMDIR/$bam2"
        samtools index -@ 4 "$merged"
    fi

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
  CON \
  PDX2_GFP_induced_rep1_SFE_ACAGTG_L002.Aligned.sortedByCoord.out.bam \
  PDX2_GFP_induced_rep2_SFM_GTCCGC_L002.Aligned.sortedByCoord.out.bam

make_track \
  IK1 \
  PDX2_IK_induced_rep1_SFN_GTGAAA_L002.Aligned.sortedByCoord.out.bam \
  PDX2_IK_induced_rep2_SFF_GCCAAT_L002.Aligned.sortedByCoord.out.bam
