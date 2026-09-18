#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IKdata)
})

erg_gr <- GRanges(
  "chr21",
  IRanges(
    38330027,
    38711780
  )
)

csaw_list <- IKdata::chipseq.load_csaw_results(
  filter_version = "raw"
)

## Explicitly use the result sets from the original ERG analysis
x <- rbindlist(
  list(
    H3K27ac =
      as.data.table(
        csaw_list[["ChIPseq_default_H3K27ac"]]
      ),
    H3K27me3 =
      as.data.table(
        csaw_list[["CUT&RUN_broad_H3K27me3"]]
      )
  ),
  idcol = "mark"
)

xgr <- GRanges(
  x$seqnames,
  IRanges(
    x$start,
    x$end
  )
)

erg <- x[
  overlapsAny(
    xgr,
    erg_gr
  )
]

erg_sig <- erg[
  !is.na(FDR) &
    FDR < 0.05 &
    direction %in% c(
      "up",
      "down"
    )
]

setorder(
  erg_sig,
  mark,
  start
)

cat(
  "\n============================================\n",
  "CANONICAL ERG DIFFERENTIAL HISTONE REGIONS\n",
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
      direction,
      rep.logFC,
      best.logFC,
      best.pos,
      FDR
    )
  ]
)

outfile <-
  "output/figure5/source_data/ERG_canonical_significant_histone_regions.tsv"

fwrite(
  erg_sig,
  outfile,
  sep = "\t"
)

cat(
  "\nWrote:\n",
  outfile,
  "\n",
  sep = ""
)
