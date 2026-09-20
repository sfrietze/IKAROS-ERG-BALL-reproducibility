#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
})

## ERG locus used in Figure 3F
erg_locus <- GRanges(
  "chr21",
  IRanges(38371790, 38525000)
)

selected_marks <- c(
  "H3K27ac",
  "H3K27me3",
  "H3K9me3",
  "H3K4me1",
  "H3K4me3"
)

## Load csaw results
csaw_list <- IKdata::chipseq.load_csaw_results(
  filter_version = "raw"
)

csaw_dt <- rbindlist(
  csaw_list,
  idcol = "mark"
)

## Clean mark names
csaw_dt[
  ,
  mark := gsub(
    ".*_(H3K[^_]+|IKAROS|ERG)$",
    "\\1",
    mark
  )
]

csaw_dt <- csaw_dt[
  mark %in% selected_marks
]

## Restrict to ERG locus
csaw_gr <- GRanges(
  seqnames = csaw_dt$seqnames,
  ranges = IRanges(
    start = csaw_dt$start,
    end = csaw_dt$end
  )
)

erg_dt <- copy(
  csaw_dt[
    overlapsAny(csaw_gr, erg_locus)
  ]
)

setorder(
  erg_dt,
  mark,
  start
)

## Significant differential regions
erg_sig <- erg_dt[
  !is.na(FDR) &
  FDR < 0.05 &
  direction %in% c("up", "down")
]

cat(
  "\n============================================\n",
  "ERG LOCUS: ALL TESTED HISTONE REGIONS\n",
  "============================================\n\n",
  sep = ""
)

print(
  erg_dt[
    ,
    .(
      mark,
      seqnames,
      start,
      end,
      FDR,
      direction,
      rep.logFC,
      best.logFC,
      best.pos
    )
  ]
)

cat(
  "\n============================================\n",
  "ERG LOCUS: SIGNIFICANT DIFFERENTIAL REGIONS\n",
  "FDR < 0.05\n",
  "============================================\n\n",
  sep = ""
)

print(
  erg_sig[
    ,
    .(
      mark,
      seqnames,
      start,
      end,
      FDR,
      direction,
      rep.logFC,
      best.logFC,
      best.pos
    )
  ]
)

cat(
  "\n============================================\n",
  "SUMMARY BY HISTONE MARK AND DIRECTION\n",
  "============================================\n\n",
  sep = ""
)

print(
  erg_sig[
    ,
    .(
      n_regions = .N,
      median_rep_logFC = median(rep.logFC, na.rm = TRUE),
      min_FDR = min(FDR, na.rm = TRUE)
    ),
    by = .(
      mark,
      direction
    )
  ][
    order(mark, direction)
  ]
)

cat(
  "\n============================================\n",
  "SIGNIFICANT REGIONS SORTED BY POSITION\n",
  "============================================\n\n",
  sep = ""
)

print(
  erg_sig[
    order(start),
    .(
      mark,
      start,
      end,
      direction,
      rep.logFC,
      FDR
    )
  ]
)

## Export
outdir <- "output/figure6/source_data"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  erg_dt,
  file.path(
    outdir,
    "ERG_locus_all_histone_regions.tsv"
  ),
  sep = "\t"
)

fwrite(
  erg_sig,
  file.path(
    outdir,
    "ERG_locus_significant_histone_regions.tsv"
  ),
  sep = "\t"
)

cat(
  "\nWrote:\n",
  file.path(outdir, "ERG_locus_all_histone_regions.tsv"),
  "\n",
  file.path(outdir, "ERG_locus_significant_histone_regions.tsv"),
  "\n",
  sep = ""
)
