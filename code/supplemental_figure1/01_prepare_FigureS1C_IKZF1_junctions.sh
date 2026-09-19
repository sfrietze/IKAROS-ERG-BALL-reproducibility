#!/usr/bin/env bash
set -euo pipefail

SJ_DIR="data/rna/star_junctions"
OUT_DIR="output/supplemental_figure1/source_data"
OUT_FILE="$OUT_DIR/IKZF1_all_junctions.tsv"

mkdir -p "$OUT_DIR"

printf "sample\tcell_line\tcondition\treplicate\tchromosome\tstart\tend\tstrand\tunique_reads\tmultimapped_reads\ttotal_reads\n" \
  > "$OUT_FILE"

find "$SJ_DIR" -maxdepth 1 -type f -name '*_induced_*.SJ.out.tab' | sort |
while read -r sj; do
    sample=$(basename "$sj" .SJ.out.tab)

    case "$sample" in
        MXP5_*) cell_line="MXP5" ;;
        PDX2_*) cell_line="PDX2" ;;
        *) echo "Unknown cell line: $sample" >&2; exit 1 ;;
    esac

    case "$sample" in
        *_GFP_*) condition="CON" ;;
        *_IK_*)  condition="IK1" ;;
        *) echo "Unknown condition: $sample" >&2; exit 1 ;;
    esac

    replicate=$(sed -E 's/.*_rep([0-9]+).*/\1/' <<< "$sample")

    awk -F '\t' -v OFS='\t' \
        -v sample="$sample" \
        -v cell_line="$cell_line" \
        -v condition="$condition" \
        -v replicate="$replicate" '
    $1 == "chr7" &&
    $2 >= 50300000 &&
    $3 <= 50410000 {
        strand = ($4 == 1 ? "+" : ($4 == 2 ? "-" : "*"))
        print sample, cell_line, condition, replicate,
              $1, $2, $3, strand, $7, $8, $7+$8
    }' "$sj" >> "$OUT_FILE"
done

echo "Created: $OUT_FILE"
