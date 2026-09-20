#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

new_file <- "data/derived/figure7/hic_mats_pool.50kb.z.Rds"

old_file <- paste0(
  "/slipstream/home/joeboyd/",
  "R_workspace.combined/IKdata.big_data/HiChIP/",
  "withRound2.n_160000000.seed_0.hic_mats_pool.50kb.z.Rds"
)

new <- readRDS(new_file)
old <- readRDS(old_file)

stopifnot(setequal(names(new), names(old)))

for (nm in names(new)) {
  a <- as.data.table(new[[nm]]@hic_2d)
  b <- as.data.table(old[[nm]]@hic_2d)

  setorder(a, i, j)
  setorder(b, i, j)

  same_coords <- identical(
    a[, .(i, j)],
    b[, .(i, j)]
  )

  d <- merge(
    a[, .(i, j, new_val = val)],
    b[, .(i, j, old_val = val)],
    by = c("i", "j"),
    all = TRUE
  )

  d[, abs_diff := abs(new_val - old_val)]

  cat(
    "\n", nm, "\n",
    "new interactions: ", nrow(a), "\n",
    "old interactions: ", nrow(b), "\n",
    "same coordinates: ", same_coords, "\n",
    "max absolute difference: ", max(d$abs_diff, na.rm = TRUE), "\n",
    "mean absolute difference: ", mean(d$abs_diff, na.rm = TRUE), "\n",
    sep = ""
  )
}
