#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

src <- "output/figure7/source_data/Figure7_ERG_rescue_GSEA_pathway_reversal.tsv.gz"
outdir <- "output/supplemental_tables"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(src))

x <- fread(src)

x[
  ,
  reversal_class := fifelse(
    significant_low_reversal & significant_high_reversal,
    "Low_and_high",
    fifelse(
      significant_high_reversal,
      "High_only",
      fifelse(
        significant_low_reversal,
        "Low_only",
        "No_significant_reversal"
      )
    )
  )
]

x[
  ,
  dose_consistent_direction :=
    is.finite(rescue_low_NES) &
    is.finite(rescue_high_NES) &
    sign(rescue_low_NES) == sign(rescue_high_NES)
]

x[
  ,
  dose_consistent_reversal :=
    rescue_low_opposite &
    rescue_high_opposite
]

setcolorder(
  x,
  c(
    "pathway",
    "size",
    "IK1_NES",
    "IK1_padj",
    "rescue_low_NES",
    "rescue_low_padj",
    "rescue_high_NES",
    "rescue_high_padj",
    "rescue_low_opposite",
    "rescue_high_opposite",
    "significant_IK1",
    "significant_rescue_low",
    "significant_rescue_high",
    "significant_low_reversal",
    "significant_high_reversal",
    "dose_consistent_direction",
    "dose_consistent_reversal",
    "reversal_class",
    "low_reversal_score",
    "high_reversal_score"
  )
)

setorder(
  x,
  -significant_high_reversal,
  -significant_low_reversal,
  -high_reversal_score,
  IK1_padj
)

fwrite(
  x,
  file.path(
    outdir,
    "Table_S12_ERG_rescue_pathways.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  x[
    significant_high_reversal |
      significant_low_reversal
  ],
  "output/figure7/source_data/Figure7_ERG_rescue_GSEA_significant_reversals.tsv",
  sep = "\t"
)

cat("Wrote rescue pathway tables\n")
cat("All pathways:", nrow(x), "\n")
cat(
  "High-dose significant reversals:",
  x[significant_high_reversal == TRUE, .N],
  "\n"
)
cat(
  "Low-dose significant reversals:",
  x[significant_low_reversal == TRUE, .N],
  "\n"
)
cat(
  "Significant at both doses:",
  x[
    significant_low_reversal == TRUE &
      significant_high_reversal == TRUE,
    .N
  ],
  "\n"
)
