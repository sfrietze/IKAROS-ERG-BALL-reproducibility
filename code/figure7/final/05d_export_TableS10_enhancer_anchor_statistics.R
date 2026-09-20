#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

atac_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7D_DAR_enrichment_statistics.tsv"
)

tf_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7D_TF_peak_state_statistics.tsv"
)

outdir <- "output/supplemental_tables"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

atac <- fread(atac_file)

atac_out <- atac[
  ,
  .(
    assay = "ATAC-seq",
    state = ATAC_state,
    loss_n,
    loss_total,
    loss_percent,
    gain_n,
    gain_total,
    gain_percent,
    odds_ratio_loss_vs_gain,
    pvalue,
    FDR
  )
]

tf <- fread(tf_file)

tf_out <- tf[
  ,
  .(
    assay = TF,
    state,
    loss_n,
    loss_total,
    loss_percent,
    gain_n,
    gain_total,
    gain_percent,
    odds_ratio_loss_vs_gain,
    pvalue,
    FDR
  )
]

out <- rbindlist(
  list(
    atac_out,
    tf_out
  ),
  use.names = TRUE
)

out[
  ,
  assay_order := match(
    assay,
    c(
      "ATAC-seq",
      "IKAROS",
      "ERG",
      "CTCF"
    )
  )
]

out[
  ,
  state_order := match(
    state,
    c(
      "Closed",
      "Open",
      "CON-specific",
      "Shared",
      "IK1-specific"
    )
  )
]

setorder(
  out,
  assay_order,
  state_order
)

out[
  ,
  c(
    "assay_order",
    "state_order"
  ) := NULL
]

fwrite(
  out,
  file.path(
    outdir,
    "Table_S10_enhancer_anchor_statistics.tsv"
  ),
  sep = "\t"
)

cat(
  "Wrote:",
  file.path(
    outdir,
    "Table_S10_enhancer_anchor_statistics.tsv"
  ),
  "\n"
)

print(out)
