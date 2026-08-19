#!/usr/bin/env bash
set -euo pipefail

INPUT="data/supplemental_figure1/S1H_bulk_ATAC"
BAMDIR="${INPUT}/bams"
OUT="${INPUT}"

samples=(
  IAH8R_rep1 IAH8R_rep2
  ICN1_rep1 ICN1_rep2
  JFK10R_rep1 JFK10R_rep2
  LAX7_rep1 LAX7_rep2
  LAX7R_rep1 LAX7R_rep2
  MXP2_rep1 MXP2_rep2
  MXP5_rep1 MXP5_rep2
  PDX2_rep1 PDX2_rep2
  SF05_rep1 SF05_rep2
)

command -v bedtools >/dev/null || {
  echo "ERROR: bedtools not found" >&2
  exit 1
}

command -v featureCounts >/dev/null || {
  echo "ERROR: featureCounts not found" >&2
  exit 1
}

for sample in "${samples[@]}"; do
  [[ -s "${BAMDIR}/${sample}.final.bam" ]] || {
    echo "ERROR: missing BAM: ${sample}" >&2
    exit 1
  }

  [[ -e "${BAMDIR}/${sample}.final.peaks" ]] || {
    echo "ERROR: missing peak file: ${sample}" >&2
    exit 1
  }
done

peak_files=()

for sample in "${samples[@]}"; do
  peak_file="${BAMDIR}/${sample}.final.peaks"

  if [[ -s "$peak_file" ]]; then
    peak_files+=("$peak_file")
  else
    echo "Skipping empty peak file: $peak_file"
  fi
done

[[ ${#peak_files[@]} -gt 0 ]] || {
  echo "ERROR: no non-empty peak files found" >&2
  exit 1
}

cat "${peak_files[@]}" |
  cut -f1-3 |
  sort -k1,1 -k2,2n |
  bedtools merge -i - \
  > "${OUT}/bulk_9cell_union_peaks.bed"

awk '
BEGIN {
  OFS="\t"
  print "GeneID","Chr","Start","End","Strand"
}
{
  print $1":"$2"-"$3,$1,$2+1,$3,"."
}
' "${OUT}/bulk_9cell_union_peaks.bed" \
  > "${OUT}/bulk_9cell_union_peaks.saf"

bams=()

for sample in "${samples[@]}"; do
  bams+=("${BAMDIR}/${sample}.final.bam")
done

featureCounts \
  -T "${SLURM_CPUS_PER_TASK:-8}" \
  -F SAF \
  -a "${OUT}/bulk_9cell_union_peaks.saf" \
  -o "${OUT}/bulk_9cell_featureCounts.txt" \
  -p \
  --countReadPairs \
  -B \
  -C \
  "${bams[@]}"

echo "Union peaks: $(wc -l < "${OUT}/bulk_9cell_union_peaks.bed")"
echo "Peak files used: ${#peak_files[@]} / ${#samples[@]}"
echo "Saved: ${OUT}/bulk_9cell_featureCounts.txt"
