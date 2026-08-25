#!/usr/bin/env bash
set -euo pipefail

ANNO="data/rna/IKZF1_junctions.tsv"
ALL="output/supplemental_figure1/source_data/IKZF1_all_junctions.tsv"
OUT="output/supplemental_figure1/source_data/IKZF1_selected_junctions.tsv"

awk -F'\t' -v OFS='\t' -v ANNO="$ANNO" '
FILENAME == ANNO {
    if (FNR == 1) next

    key = $2 SUBSEP $3
    jname[key] = $1
    jstart[key] = $2
    jend[key] = $3
    jorder[++nj] = key
    next
}

FNR == 1 { next }

{
    s = $1

    if (!(s in seen_sample)) {
        seen_sample[s] = 1
        samples[++ns] = s
        cell[s] = $2
        condition[s] = $3
        replicate[s] = $4
    }

    key = $6 SUBSEP $7

    if (key in jname) {
        unique_reads[s SUBSEP key] = $9
        multi_reads[s SUBSEP key] = $10
        total_reads[s SUBSEP key] = $11
        denom[s] += $11
    }
}

END {
    print "sample","cell_line","condition","replicate",
          "junction","start","end",
          "unique_reads","multimapped_reads","total_reads",
          "junction_fraction"

    for (i = 1; i <= ns; i++) {
        s = samples[i]

        for (j = 1; j <= nj; j++) {
            key = jorder[j]
            k = s SUBSEP key

            u = (k in unique_reads) ? unique_reads[k] : 0
            m = (k in multi_reads) ? multi_reads[k] : 0
            t = (k in total_reads) ? total_reads[k] : 0
            f = denom[s] > 0 ? t / denom[s] : 0

            print s, cell[s], condition[s], replicate[s],
                  jname[key], jstart[key], jend[key],
                  u, m, t, f
        }
    }
}
' "$ANNO" "$ALL" > "$OUT"

echo "Created: $OUT"
echo -n "Rows: "
awk 'END {print NR-1}' "$OUT"
