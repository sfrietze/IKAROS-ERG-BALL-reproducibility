#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
})

region_file <- "output/figure7/final/source_data/Figure7G_ERG_Opposite_vs_Concordant_maelstrom_input.tsv"

ik_con_files <- c(
  "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/CTRL_r1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",
  "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/CTRL_r2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak"
)

ik_ik1_files <- c(
  "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/IK1_r1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",
  "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/IK1_r2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak"
)

outfile <- "output/figure7/final/source_data/Figure7H_IKAROS_overlap_Opposite_vs_Concordant_ERG_regions.tsv"

read_np <- function(f) {
  x <- fread(f, header = FALSE)

  GRanges(
    seqnames = x[[1]],
    ranges = IRanges(
      start = as.integer(x[[2]]) + 1L,
      end = as.integer(x[[3]])
    )
  )
}

read_regions <- function(f) {
  x <- fread(f)

  z <- tstrsplit(
    x$loc,
    "[:-]",
    perl = TRUE
  )

  gr <- GRanges(
    seqnames = z[[1]],
    ranges = IRanges(
      start = as.integer(z[[2]]),
      end = as.integer(z[[3]])
    )
  )

  mcols(gr)$group <- x$cluster
  gr
}

regions <- read_regions(region_file)

stopifnot(
  sum(mcols(regions)$group == "Opposite") == 25L,
  sum(mcols(regions)$group == "Concordant") == 109L
)

ik_con <- reduce(
  do.call(
    c,
    lapply(ik_con_files, read_np)
  )
)

ik_ik1 <- reduce(
  do.call(
    c,
    lapply(ik_ik1_files, read_np)
  )
)

ik_any <- reduce(
  c(
    ik_con,
    ik_ik1
  )
)

test_overlap <- function(peaks, label) {

  hit <- countOverlaps(
    regions,
    peaks,
    ignore.strand = TRUE
  ) > 0

  d <- data.table(
    group = mcols(regions)$group,
    hit = hit
  )

  tab <- table(
    factor(
      d$group,
      levels = c(
        "Opposite",
        "Concordant"
      )
    ),
    factor(
      d$hit,
      levels = c(
        TRUE,
        FALSE
      )
    )
  )

  ft <- fisher.test(tab)

  out <- d[
    ,
    .(
      IKAROS_positive = sum(hit),
      total_ERG_regions = .N,
      percent_IKAROS_positive = 100 * mean(hit)
    ),
    by = group
  ]

  out[
    ,
    condition := label
  ]

  out[
    group == "Opposite",
    `:=`(
      odds_ratio = unname(ft$estimate),
      fisher_pvalue = ft$p.value,
      ci_low = ft$conf.int[1],
      ci_high = ft$conf.int[2]
    )
  ]

  cat("\n===== ", label, " =====\n", sep = "")

  print(
    out[
      ,
      .(
        group,
        IKAROS_positive,
        total_ERG_regions,
        percent_IKAROS_positive
      )
    ]
  )

  cat(
    sprintf(
      "OR Opposite vs Concordant = %.3f\n",
      unname(ft$estimate)
    )
  )

  cat(
    sprintf(
      "Fisher P = %.4g\n",
      ft$p.value
    )
  )

  out
}

res <- rbindlist(
  list(
    test_overlap(
      ik_con,
      "IKAROS_CON"
    ),
    test_overlap(
      ik_ik1,
      "IKAROS_IK1"
    ),
    test_overlap(
      ik_any,
      "IKAROS_any_condition"
    )
  ),
  use.names = TRUE,
  fill = TRUE
)

setcolorder(
  res,
  c(
    "condition",
    "group",
    "IKAROS_positive",
    "total_ERG_regions",
    "percent_IKAROS_positive",
    "odds_ratio",
    "ci_low",
    "ci_high",
    "fisher_pvalue"
  )
)

fwrite(
  res,
  outfile,
  sep = "\t"
)

cat(
  "\nWrote:",
  outfile,
  "\n"
)
