#!/usr/bin/env python3

import gzip
import re
from collections import defaultdict

import pandas as pd

COUNTS = "data/rna/raw_counts.tsv"
GTF = "/slipstream_old/home/sethandy/reference/gencode.v36.annotation.gtf"
OUT = "data/rna/induction_TPM.tsv.gz"

exons = defaultdict(list)
gene_name = {}

with open(GTF) as fh:
    for line in fh:
        if line.startswith("#"):
            continue

        fields = line.rstrip().split("\t")
        if fields[2] != "exon":
            continue

        chrom, start, end, attrs = (
            fields[0],
            int(fields[3]),
            int(fields[4]),
            fields[8],
        )

        gid = re.search(r'gene_id "([^"]+)"', attrs)
        gname = re.search(r'gene_name "([^"]+)"', attrs)

        if gid is None:
            continue

        gid = gid.group(1)

        exons[gid].append((chrom, start, end))

        if gname:
            gene_name[gid] = gname.group(1)


def merged_length(intervals):
    by_chr = defaultdict(list)

    for chrom, start, end in intervals:
        by_chr[chrom].append((start, end))

    total = 0

    for chrom_intervals in by_chr.values():
        chrom_intervals.sort()

        cur_start, cur_end = chrom_intervals[0]

        for start, end in chrom_intervals[1:]:
            if start <= cur_end + 1:
                cur_end = max(cur_end, end)
            else:
                total += cur_end - cur_start + 1
                cur_start, cur_end = start, end

        total += cur_end - cur_start + 1

    return total


lengths = {
    gid: merged_length(intervals)
    for gid, intervals in exons.items()
}

counts = pd.read_csv(COUNTS, sep="\t")

sample_cols = [
    c for c in counts.columns
    if c != "GeneID"
]

counts["gene_length_bp"] = counts["GeneID"].map(lengths)
counts["Gene"] = counts["GeneID"].map(gene_name)

missing = counts["gene_length_bp"].isna().sum()
print("Genes without GTF length:", missing)

x = counts.dropna(subset=["gene_length_bp"]).copy()

length_kb = x["gene_length_bp"] / 1000.0

for sample in sample_cols:
    rpk = x[sample] / length_kb
    x[sample] = rpk / rpk.sum() * 1e6

out = x[
    ["GeneID", "Gene", "gene_length_bp"] + sample_cols
]

out.to_csv(
    OUT,
    sep="\t",
    index=False,
    compression="gzip",
)

erg = out[out["Gene"] == "ERG"]

print("\nERG TPM:")
print(
    erg[
        ["GeneID", "Gene", "gene_length_bp"] + sample_cols
    ].to_string(index=False)
)

print("\nWrote:", OUT)
