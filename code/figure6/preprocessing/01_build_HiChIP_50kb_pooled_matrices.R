#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dthic)
})

infile <- "data/figure6/hichip/hic_mats_replicates.Rds"
outdir <- "data/derived/figure6"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(infile)) {
  stop("Missing input: ", infile)
}

hic_mats <- readRDS(infile)

required <- c(
  "IK1_rep1_S3",
  "IK1_rep2_S4",
  "CTRL_rep1_S1",
  "CTRL_rep2_S2"
)

if (!setequal(names(hic_mats), required)) {
  stop(
    "Unexpected matrix names: ",
    paste(names(hic_mats), collapse = ", ")
  )
}

hic_mats_pool <- list(
  IK1_pooled =
    hic_mats$IK1_rep1_S3 +
    hic_mats$IK1_rep2_S4,
  CTRL_pooled =
    hic_mats$CTRL_rep1_S1 +
    hic_mats$CTRL_rep2_S2
)

hic_mats_pool_50kb <- lapply(
  hic_mats_pool,
  dthic::decrease_resolution,
  pool_factor = 5
)

hic_mats_pool_50kb_z <- lapply(
  hic_mats_pool_50kb,
  dthic::apply_diagonal_zscore
)

saveRDS(
  hic_mats_pool,
  file.path(
    outdir,
    "hic_mats_pooled.10kb.Rds"
  )
)

saveRDS(
  hic_mats_pool_50kb,
  file.path(
    outdir,
    "hic_mats_pool.50kb.Rds"
  )
)

saveRDS(
  hic_mats_pool_50kb_z,
  file.path(
    outdir,
    "hic_mats_pool.50kb.z.Rds"
  )
)

cat(
  "Wrote:\n",
  file.path(outdir, "hic_mats_pooled.10kb.Rds"),
  "\n",
  file.path(outdir, "hic_mats_pool.50kb.Rds"),
  "\n",
  file.path(outdir, "hic_mats_pool.50kb.z.Rds"),
  "\n",
  sep = ""
)
