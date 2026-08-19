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
  "IK1_rep2_RawCC"
)

if (!all(required %in% names(x))) {
  stop(
    "Missing columns: ",
    paste(setdiff(required, names(x)), collapse = ", ")
  )
}

plot_dt <- rbindlist(
  list(
    data.table(
      value = x$CTRL_rep1_RawCC + 1,
      condition = "CON",
      replicate = "Rep1"
    ),
    data.table(
      value = x$CTRL_rep2_RawCC + 1,
      condition = "CON",
      replicate = "Rep2"
    ),
    data.table(
      value = x$IK1_rep1_RawCC + 1,
      condition = "IK1",
      replicate = "Rep1"
    ),
    data.table(
      value = x$IK1_rep2_RawCC + 1,
      condition = "IK1",
      replicate = "Rep2"
    )
  )
)

plot_dt[
  ,
  log_value := log10(value)
]

plot_dt[
  ,
  condition := factor(
    condition,
    levels = c("CON", "IK1")
  )
]

plot_dt[
  ,
  replicate := factor(
    replicate,
    levels = c("Rep1", "Rep2")
  )
]

rep_colors <- c(
  "Rep1" = "#999999",
  "Rep2" = "#E69F00"
)

p <- ggplot(
  plot_dt,
  aes(
    x = log_value,
    color = replicate,
    fill = replicate
  )
) +
  geom_density(
    alpha = 0.30,
    linewidth = 0.7
  ) +
  facet_wrap(
    ~condition,
    ncol = 1
  ) +
  scale_color_manual(
    values = rep_colors
  ) +
  scale_fill_manual(
    values = rep_colors
  ) +
  labs(
    x = expression("HiChIP " * log[10] * " (intensity)"),
    y = "Density",
    fill = "Replicate",
    color = "Replicate"
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.5
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      size = 12
    ),
    legend.position = "top"
  )

ggsave(
  file.path(
    outdir,
    "SFigure6A_HiChIP_replicate_density.pdf"
  ),
  p,
  width = 4.2,
  height = 5.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "SFigure6A_HiChIP_replicate_density.png"
  ),
  p,
  width = 4.2,
  height = 5.5,
  dpi = 300,
  bg = "white"
)

fwrite(
  plot_dt,
  file.path(
    source_dir,
    "SFigure6A_HiChIP_replicate_density.tsv"
  ),
  sep = "\t"
)

cat(
  "Rows:",
  nrow(x),
  "\n"
)

cat(
  "Figure:",
  file.path(
    outdir,
    "SFigure6A_HiChIP_replicate_density.pdf"
  ),
  "\n"
)
