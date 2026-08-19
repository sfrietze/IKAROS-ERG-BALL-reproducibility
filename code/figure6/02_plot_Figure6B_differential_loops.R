#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

project_dir <- normalizePath(".", mustWork = TRUE)

data_dir <- file.path(
  project_dir,
  "data",
  "figure6"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure6"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

diff_dt <- readRDS(
  file.path(
    data_dir,
    "Figure6B_HiChIP_differential_loops.rds"
  )
) |>
  as.data.table()

fdr_thresh <- 0.05

stopifnot(
  all(
    c(
      "logFC",
      "FDR"
    ) %in% names(diff_dt)
  )
)

diff_dt[
  ,
  significance := "NS"
]

diff_dt[
  FDR < fdr_thresh &
    logFC > 0,
  significance := "Gain"
]

diff_dt[
  FDR < fdr_thresh &
    logFC < 0,
  significance := "Loss"
]

diff_dt[
  ,
  plot_logFC := pmax(
    pmin(
      logFC,
      6
    ),
    -6
  )
]

diff_dt[
  ,
  minus_log10_fdr := -log10(
    pmax(FDR, .Machine$double.xmin)
  )
]

diff_dt[
  ,
  significance := factor(
    significance,
    levels = c(
      "NS",
      "Loss",
      "Gain"
    )
  )
]

legend_counts <- diff_dt[
  ,
  .N,
  by = significance
]

get_n <- function(x) {
  n <- legend_counts[
    as.character(significance) == x,
    N
  ]

  if (length(n) == 0L) {
    n <- 0L
  }

  n
}

legend_labels <- c(
  "NS" = "NS",
  "Loss" = sprintf(
    "Loss (n = %s)",
    format(get_n("Loss"), big.mark = ",", scientific = FALSE)
  ),
  "Gain" = sprintf(
    "Gain (n = %s)",
    format(get_n("Gain"), big.mark = ",", scientific = FALSE)
  )
)

p <- ggplot(
  diff_dt,
  aes(
    x = plot_logFC,
    y = minus_log10_fdr,
    color = significance
  )
) +
  geom_point(
    size = 0.7,
    alpha = 0.7
  ) +
  geom_hline(
    yintercept = -log10(
      fdr_thresh
    ),
    linetype = "dashed",
    linewidth = 0.4
  ) +
  scale_color_manual(
    values = c(
      "NS" = "grey70",
      "Loss" = "blue",
      "Gain" = "red"
    ),
    breaks = c("NS", "Loss", "Gain"),
    labels = legend_labels[
      c("NS", "Loss", "Gain")
    ],
    name = NULL
  ) +
  labs(
    x = expression(log[2]~fold~change),
    y = expression(-log[10]~FDR),
    color = NULL
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    outdir,
    "Figure6B_H3K27ac_HiChIP_differential_loops.pdf"
  ),
  p,
  width = 4.5,
  height = 4.5,
  device = cairo_pdf
)

fwrite(
  diff_dt,
  file.path(
    source_dir,
    "Figure6B_H3K27ac_HiChIP_differential_loops.tsv"
  ),
  sep = "\t"
)

message(
  "Tested loops: ",
  nrow(diff_dt)
)

message(
  "Gain: ",
  sum(
    diff_dt$significance == "Gain"
  )
)

message(
  "Loss: ",
  sum(
    diff_dt$significance == "Loss"
  )
)

message(
  "Figure written to: ",
  file.path(
    outdir,
    "Figure6B_H3K27ac_HiChIP_differential_loops.pdf"
  )
)
