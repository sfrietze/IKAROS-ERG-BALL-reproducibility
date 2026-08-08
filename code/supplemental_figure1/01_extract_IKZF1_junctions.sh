#!/usr/bin/env bash
set -euo pipefail

SJ_DIR="data/rna/star_junctions"
OUT_DIR="output/supplemental_figure1/source_data"
OUT_FILE="$OUT_DIR/IKZF1_E3_junction_comparison.tsv"

mkdir -p "$OUT_DIR"

printf "sample\tcell_line\tcondition\treplicate\tE3_E4_reads\tE3_E8_reads\tE3_E8_fraction\tE3_E8_to_E3_E4_ratio\n" \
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

    read -r e3e4 e3e8 < <(
        awk -F '\t' '
        BEGIN {
            e3e4 = 0
            e3e8 = 0
        }
        $1 == "chr7" && $2 == 50327758 && $3 == 50376532 {
            e3e4 = $7 + $8
        }
        $1 == "chr7" && $2 == 50327758 && $3 == 50399917 {
            e3e8 = $7 + $8
        }
        END {
            print e3e4, e3e8
        }
        ' "$sj"
    )

    fraction=$(awk -v a="$e3e4" -v b="$e3e8" \
      'BEGIN { if ((a+b) > 0) print b/(a+b); else print "NA" }')

    ratio=$(awk -v a="$e3e4" -v b="$e3e8" \
      'BEGIN { if (a > 0) print b/a; else print "NA" }')

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "$sample" "$cell_line" "$condition" "$replicate" \
      "$e3e4" "$e3e8" "$fraction" "$ratio" \
      >> "$OUT_FILE"
done

n=$(awk 'END {print NR-1}' "$OUT_FILE")

if [[ "$n" -ne 8 ]]; then
    echo "ERROR: expected 8 samples, found $n" >&2
    exit 1
fi

echo "Created: $OUT_FILE"
column -t -s $'\t' "$OUT_FILE"
