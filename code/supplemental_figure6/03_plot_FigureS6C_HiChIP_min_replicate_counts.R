#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "data/figure6/Figure6B_HiChIP_differential_loops.rds"

outdir <- "output/supplemental_figure6/final"
source_dir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

x <- as.data.table(readRDS(infile))

required <- c(
  "CTRL_rep1_RawCC",
  "CTRL_rep2_RawCC",
  "IK1_rep1_RawCC",
  "IK1_rep2_RawCC",
  "PValue"
)

if (!all(required %in% names(x))) {
  stop(
    "Missing columns: ",
    paste(setdiff(required, names(x)), collapse = ", ")
  )
}

plot_dt <- x[
  ,
  .(
    min_CTRL_RawCC = pmin(
      CTRL_rep1_RawCC,
      CTRL_rep2_RawCC,
      na.rm = TRUE
    ),
    min_IK1_RawCC = pmin(
      IK1_rep1_RawCC,
      IK1_rep2_RawCC,
      na.rm = TRUE
    ),
    PValue
  )
]

plot_dt[
  ,
  neglog10_PValue := -log10(PValue)
]

plot_dt[
  !is.finite(neglog10_PValue),
  neglog10_PValue := 10
]

plot_dt[
  neglog10_PValue > 10,
  neglog10_PValue := 10
]

p <- ggplot(
  plot_dt,
  aes(
    x = min_CTRL_RawCC,
    y = min_IK1_RawCC,
    color = neglog10_PValue
  )
) +
  geom_point(
    alpha = 0.55,
    size = 1.1
  ) +
  scale_color_gradient(
    low = "grey90",
    high = "red",
    limits = c(0, 10),
    breaks = c(
      0,
      2.5,
      5,
      7.5,
      10
    ),
    name = "-log10(PValue)"
  ) +
  labs(
    x = "min_CTRL_RawCC",
    y = "min_IK1_RawCC"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "right"
  )

ggsave(
  file.path(
    outdir,
    "SFigure6C_HiChIP_min_replicate_counts.pdf"
  ),
  p,
  width = 6.2,
  height = 5.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "SFigure6C_HiChIP_min_replicate_counts.png"
  ),
  p,
  width = 6.2,
  height = 5.2,
  dpi = 300,
  bg = "white"
)

fwrite(
  plot_dt,
  file.path(
    source_dir,
    "SFigure6C_HiChIP_min_replicate_counts.tsv"
  ),
  sep = "\t"
)

cat("Loops plotted:", nrow(plot_dt), "\n")
