#!/usr/bin/env bash
set -euo pipefail

manifest="data/atac/atac_samples.tsv"
outdir="data/atac"

mkdir -p "$outdir"

awk -F'\t' 'NR > 1 {print $6}' "$manifest" |
while read -r peak; do
  awk 'BEGIN{OFS="\t"} $1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ {print $1,$2,$3}' "$peak"
done |
sort -k1,1V -k2,2n -k3,3n |
bedtools merge -i - \
> "$outdir/consensus_peaks.bed"

awk 'BEGIN{
  OFS="\t"
  print "GeneID","Chr","Start","End","Strand"
}
{
  id=$1":"$2"-"$3
  print id,$1,$2+1,$3,"."
}' "$outdir/consensus_peaks.bed" \
> "$outdir/consensus_peaks.saf"

mapfile -t samples < <(
  awk -F'\t' 'NR > 1 {print $1}' "$manifest"
)

mapfile -t bams < <(
  awk -F'\t' 'NR > 1 {print $5}' "$manifest"
)

featureCounts \
  -T 8 \
  -F SAF \
  -a "$outdir/consensus_peaks.saf" \
  -o "$outdir/featureCounts_raw.txt" \
  -p \
  --countReadPairs \
  -B \
  -C \
  "${bams[@]}"

{
  printf "PeakID"
  for sample in "${samples[@]}"; do
    printf "\t%s" "$sample"
  done
  printf "\n"

  awk 'BEGIN{OFS="\t"} NR > 2 {
    printf "%s", $1
    for (i=7; i<=NF; i++) {
      printf "\t%s", $i
    }
    printf "\n"
  }' "$outdir/featureCounts_raw.txt"
} > "$outdir/raw_peak_counts.tsv"

printf "Consensus peaks: %s\n" \
  "$(wc -l < "$outdir/consensus_peaks.bed")"

printf "Count matrix rows: %s\n" \
  "$(( $(wc -l < "$outdir/raw_peak_counts.tsv") - 1 ))"
