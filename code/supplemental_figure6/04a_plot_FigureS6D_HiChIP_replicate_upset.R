#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(UpSetR)
})

infile <- "data/figure6/Figure6B_HiChIP_differential_loops.rds"

outdir <- "output/supplemental_figure6/final"
source_dir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

x <- as.data.table(readRDS(infile))

required <- c(
  "CTRL_rep1_QVal",
  "CTRL_rep2_QVal",
  "IK1_rep1_QVal",
  "IK1_rep2_QVal"
)

if (!all(required %in% names(x))) {
  stop(
    "Missing columns: ",
    paste(setdiff(required, names(x)), collapse = ", ")
  )
}

up <- x[
  ,
  .(
    H3K27ac_IK1_rep2 = as.integer(IK1_rep2_QVal < 0.01),
    H3K27ac_CON_rep1 = as.integer(CTRL_rep1_QVal < 0.01),
    H3K27ac_CON_rep2 = as.integer(CTRL_rep2_QVal < 0.01),
    H3K27ac_IK1_rep1 = as.integer(IK1_rep1_QVal < 0.01)
  )
]

up <- up[
  rowSums(up) > 0
]

combo_dt <- up[
  ,
  .N,
  by = .(
    H3K27ac_IK1_rep2,
    H3K27ac_CON_rep1,
    H3K27ac_CON_rep2,
    H3K27ac_IK1_rep1
  )
][
  order(-N)
]

fwrite(
  combo_dt,
  file.path(
    source_dir,
    "SFigure6D_HiChIP_replicate_intersections.tsv"
  ),
  sep = "\t"
)

cat("Loops significant in >=1 replicate:", nrow(up), "\n\n")
cat("Top intersections:\n")
print(combo_dt)

pdf(
  file.path(
    outdir,
    "SFigure6D_HiChIP_replicate_upset.pdf"
  ),
  width = 6.5,
  height = 5.5,
  useDingbats = FALSE
)

upset(
  as.data.frame(up),
  sets = c(
    "H3K27ac_IK1_rep2",
    "H3K27ac_CON_rep1",
    "H3K27ac_CON_rep2",
    "H3K27ac_IK1_rep1"
  ),
  keep.order = TRUE,
  nsets = 4,
  nintersects = 15,
  order.by = "freq",
  decreasing = TRUE,
  mb.ratio = c(0.62, 0.38),
  point.size = 2.7,
  line.size = 0.8,
  mainbar.y.label = "Interaction size",
  sets.x.label = "Set size",
  text.scale = c(
    1.15,
    1.05,
    1,
    1,
    1,
    1
  )
)

dev.off()
