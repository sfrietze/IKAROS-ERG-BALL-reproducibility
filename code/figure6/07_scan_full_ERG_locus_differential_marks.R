#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IKdata)
})

target_gene <- "ERG"
gene_flank_bp <- 50000L

selected_marks <- c(
  "H3K27ac",
  "H3K27me3",
  "H3K9me3",
  "H3K4me1",
  "H3K4me3"
)

## ------------------------------------------------------------
## ERG coordinates from annotation
## ------------------------------------------------------------

ex_all <- IKdata::rna.reference(
  feature.type = "exon"
)

erg_gr <- ex_all[
  !is.na(ex_all$gene_name) &
    ex_all$gene_name == target_gene
]

erg_range <- range(
  erg_gr,
  ignore.strand = TRUE
)

erg_chr <- as.character(
  seqnames(erg_range)
)[1]

erg_start <- start(erg_range)
erg_end <- end(erg_range)

scan_start <- max(
  1L,
  erg_start - gene_flank_bp
)

scan_end <-
  erg_end + gene_flank_bp

scan_gr <- GRanges(
  erg_chr,
  IRanges(
    scan_start,
    scan_end
  )
)

cat(
  "\n============================================\n",
  "FULL ERG HISTONE SCAN\n",
  "============================================\n",
  "ERG gene: ",
  erg_chr, ":",
  erg_start, "-",
  erg_end, "\n",
  "Scan interval: ",
  scan_start, "-",
  scan_end, "\n",
  sep = ""
)

## ------------------------------------------------------------
## Load differential histone regions
## ------------------------------------------------------------

csaw_list <- IKdata::chipseq.load_csaw_results(
  filter_version = "raw"
)

csaw_dt <- rbindlist(
  csaw_list,
  idcol = "mark"
)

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

csaw_gr <- GRanges(
  seqnames = csaw_dt$seqnames,
  ranges = IRanges(
    csaw_dt$start,
    csaw_dt$end
  )
)

erg_dt <- copy(
  csaw_dt[
    overlapsAny(
      csaw_gr,
      scan_gr
    )
  ]
)

setorder(
  erg_dt,
  mark,
  start
)

erg_sig <- erg_dt[
  !is.na(FDR) &
    FDR < 0.05 &
    direction %in% c(
      "up",
      "down"
    )
]

cat(
  "\n============================================\n",
  "SIGNIFICANT DIFFERENTIAL HISTONE REGIONS\n",
  "FDR < 0.05\n",
  "============================================\n\n",
  sep = ""
)

print(
  erg_sig[
    order(start),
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

cat(
  "\n============================================\n",
  "SUMMARY BY MARK AND DIRECTION\n",
  "============================================\n\n",
  sep = ""
)

print(
  erg_sig[
    ,
    .(
      n_regions = .N,
      median_rep_logFC = median(
        rep.logFC,
        na.rm = TRUE
      ),
      min_FDR = min(
        FDR,
        na.rm = TRUE
      )
    ),
    by = .(
      mark,
      direction
    )
  ][
    order(mark, direction)
  ]
)

## ------------------------------------------------------------
## Explicitly inspect promoter-side portion that was absent
## from the previous truncated locus scan
## ------------------------------------------------------------

old_end <- 38525000L

cat(
  "\n============================================\n",
  "SIGNIFICANT REGIONS BEYOND OLD PLOT END\n",
  "chr21:", old_end + 1L, "-", scan_end, "\n",
  "============================================\n\n",
  sep = ""
)

print(
  erg_sig[
    end > old_end,
    .(
      mark,
      start,
      end,
      direction,
      rep.logFC,
      best.logFC,
      FDR
    )
  ]
)

## ------------------------------------------------------------
## Export
## ------------------------------------------------------------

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
    "ERG_full_locus_all_histone_regions.tsv"
  ),
  sep = "\t"
)

fwrite(
  erg_sig,
  file.path(
    outdir,
    "ERG_full_locus_significant_histone_regions.tsv"
  ),
  sep = "\t"
)

cat(
  "\nWrote full-locus histone tables.\n"
)
