#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

srcdir <- "output/figure8/source_data"

infile <- file.path(
  srcdir,
  "Figure7_ERG_rescue_GSEA_all_contrasts.tsv.gz"
)

stopifnot(file.exists(infile))

x <- fread(infile)

keep <- c(
  "IK1",
  "ERG_rescue_low",
  "ERG_rescue_high"
)

x <- x[analysis %in% keep]

wide <- dcast(
  x,
  pathway + size ~ analysis,
  value.var = c("NES", "padj")
)

setnames(
  wide,
  c(
    "NES_IK1",
    "NES_ERG_rescue_low",
    "NES_ERG_rescue_high",
    "padj_IK1",
    "padj_ERG_rescue_low",
    "padj_ERG_rescue_high"
  ),
  c(
    "IK1_NES",
    "rescue_low_NES",
    "rescue_high_NES",
    "IK1_padj",
    "rescue_low_padj",
    "rescue_high_padj"
  )
)

wide[
  ,
  rescue_low_opposite :=
    is.finite(IK1_NES) &
    is.finite(rescue_low_NES) &
    sign(IK1_NES) == -sign(rescue_low_NES)
]

wide[
  ,
  rescue_high_opposite :=
    is.finite(IK1_NES) &
    is.finite(rescue_high_NES) &
    sign(IK1_NES) == -sign(rescue_high_NES)
]

wide[
  ,
  significant_IK1 :=
    !is.na(IK1_padj) &
    IK1_padj < 0.05
]

wide[
  ,
  significant_rescue_low :=
    !is.na(rescue_low_padj) &
    rescue_low_padj < 0.05
]

wide[
  ,
  significant_rescue_high :=
    !is.na(rescue_high_padj) &
    rescue_high_padj < 0.05
]

wide[
  ,
  significant_high_reversal :=
    significant_IK1 &
    significant_rescue_high &
    rescue_high_opposite
]

wide[
  ,
  significant_low_reversal :=
    significant_IK1 &
    significant_rescue_low &
    rescue_low_opposite
]

wide[
  ,
  high_reversal_score :=
    fifelse(
      significant_high_reversal,
      abs(IK1_NES) + abs(rescue_high_NES),
      NA_real_
    )
]

wide[
  ,
  low_reversal_score :=
    fifelse(
      significant_low_reversal,
      abs(IK1_NES) + abs(rescue_low_NES),
      NA_real_
    )
]

setorder(
  wide,
  -significant_high_reversal,
  -high_reversal_score,
  IK1_padj
)

stopifnot(
  nrow(wide) == 2031L,
  !anyDuplicated(wide$pathway),
  wide[significant_high_reversal == TRUE, .N] == 24L,
  wide[significant_low_reversal == TRUE, .N] == 10L,
  wide[
    significant_low_reversal == TRUE &
      significant_high_reversal == FALSE,
    .N
  ] == 0L
)

fwrite(
  wide,
  file.path(
    srcdir,
    "Figure7_ERG_rescue_GSEA_pathway_reversal.tsv.gz"
  ),
  sep = "\t"
)

dir.create(
  "output/supplemental_tables",
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  wide,
  "output/supplemental_tables/Table_S15_IK1_ERG_ERT2_pathways.tsv.gz",
  sep = "\t"
)

cat("\n===== SIGNIFICANT HIGH-DOSE PATHWAY REVERSALS =====\n")

print(
  wide[
    significant_high_reversal == TRUE,
    .(
      pathway,
      IK1_NES,
      IK1_padj,
      rescue_low_NES,
      rescue_low_padj,
      rescue_high_NES,
      rescue_high_padj,
      high_reversal_score
    )
  ][1:min(.N, 40)]
)

cat("\nN significant high-dose reversals: ",
    wide[significant_high_reversal == TRUE, .N],
    "\n",
    sep = "")

cat("N significant low-dose reversals: ",
    wide[significant_low_reversal == TRUE, .N],
    "\n",
    sep = "")
