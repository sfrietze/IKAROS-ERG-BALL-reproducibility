#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/supplemental_figure7/source_data/FigureS7L_differential_loop_clustering_null.tsv"

outfile <- "output/supplemental_figure7/FigureS7L_differential_loop_clustering_null.pdf"

x <- fread(infile)

metric <- "fraction_in_multiloop_domains"

null <- x[
  type == "Null",
  get(metric)
]

obs <- x[
  type == "Observed",
  get(metric)
][1]

empirical_p <- (
  1 + sum(null >= obs)
) / (
  1 + length(null)
)

plot_dt <- data.table(
  value = null
)

p <- ggplot(
  plot_dt,
  aes(x = value)
) +
  geom_histogram(
    bins = 35,
    boundary = 0,
    color = "white",
    linewidth = 0.2
  ) +
  geom_vline(
    xintercept = obs,
    linewidth = 0.9
  ) +
  annotate(
    "text",
    x = obs,
    y = Inf,
    label = sprintf(
      "Observed = %.1f%%",
      100 * obs
    ),
    hjust = 1.05,
    vjust = 1.7,
    size = 3.3
  ) +
  annotate(
    "text",
    x = obs,
    y = Inf,
    label = "Empirical P < 0.001",
    hjust = 1.05,
    vjust = 3.2,
    size = 3.1
  ) +
  scale_x_continuous(
    labels = function(z) {
      paste0(
        round(100 * z),
        "%"
      )
    }
  ) +
  labs(
    x = "Loops in multi-loop domains",
    y = "Matched random sets"
  ) +
  theme_classic(
    base_size = 10
  )

ggsave(
  outfile,
  p,
  width = 3.3,
  height = 2.7,
  device = cairo_pdf
)

cat(
  "Observed:",
  obs,
  "\n"
)

cat(
  "Null mean:",
  mean(null),
  "\n"
)

cat(
  "Null 95% interval:",
  quantile(
    null,
    c(0.025, 0.975)
  ),
  "\n"
)

cat(
  "Empirical P:",
  empirical_p,
  "\n"
)

cat(
  "Figure:",
  outfile,
  "\n"
)
