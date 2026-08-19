#!/usr/bin/env bash
set -euo pipefail

indir="${FIG1_STAR_DIR:-}"

if [[ -z "$indir" ]]; then
    echo "ERROR: FIG1_STAR_DIR is not set." >&2
    echo "Set FIG1_STAR_DIR to the directory containing STAR ReadsPerGene.out.tab files." >&2
    echo "The processed count matrix is already provided as data/rna/raw_counts.tsv." >&2
    exit 1
fi
manifest="data/rna/sample_metadata.tsv"
outfile="data/rna/raw_counts.tsv"

tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT

awk -F'\t' 'NR>1{print $1}' "$manifest" |
while read -r sample; do

    case "$sample" in
        M24C_1) star="MXP5_GFP_notInduced_rep1_MX1_S9_L002" ;;
        M24C_2) star="MXP5_GFP_notInduced_rep2_MX5_S13_L002" ;;
        M24IK1_1) star="MXP5_IK_induced_rep1_MX4_S12_L002" ;;
        M24IK1_2) star="MXP5_IK_induced_rep2_MX8_S16_L002" ;;
        P24C_1) star="PDX2_GFP_induced_rep1_SFE_ACAGTG_L002" ;;
        P24C_2) star="PDX2_GFP_induced_rep2_SFM_GTCCGC_L002" ;;
        P24IK1_1) star="PDX2_IK_induced_rep1_SFN_GTGAAA_L002" ;;
        P24IK1_2) star="PDX2_IK_induced_rep2_SFF_GCCAAT_L002" ;;
        *) echo "Unknown sample: $sample"; exit 1 ;;
    esac

    awk -v OFS='\t' '
        $1 !~ /^N_/ {
            print $1,$2
        }
    ' "$indir/${star}.ReadsPerGene.out.tab" \
    > "$tmpdir/${sample}.tsv"

done

cp "$tmpdir/M24C_1.tsv" "$tmpdir/base.tsv"

cut -f1 "$tmpdir/base.tsv" > "$outfile"

for s in M24C_1 M24C_2 M24IK1_1 M24IK1_2 P24C_1 P24C_2 P24IK1_1 P24IK1_2
do
    cut -f2 "$tmpdir/${s}.tsv" > "$tmpdir/${s}.counts"
done

paste \
    "$outfile" \
    "$tmpdir"/M24C_1.counts \
    "$tmpdir"/M24C_2.counts \
    "$tmpdir"/M24IK1_1.counts \
    "$tmpdir"/M24IK1_2.counts \
    "$tmpdir"/P24C_1.counts \
    "$tmpdir"/P24C_2.counts \
    "$tmpdir"/P24IK1_1.counts \
    "$tmpdir"/P24IK1_2.counts \
| awk 'BEGIN{
        OFS="\t"
        print "GeneID","M24C_1","M24C_2","M24IK1_1","M24IK1_2","P24C_1","P24C_2","P24IK1_1","P24IK1_2"
        next
     }
     {print}' \
> "$tmpdir/raw_counts.tsv"

mv "$tmpdir/raw_counts.tsv" "$outfile"

echo
echo "Wrote:"
echo "  $outfile"

echo
head -3 "$outfile" | column -t
