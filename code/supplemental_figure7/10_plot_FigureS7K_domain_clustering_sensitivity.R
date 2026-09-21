#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

x <- fread(
  "output/figure7/source_data/Figure7_domain_clustering_sensitivity.tsv"
)

long <- melt(
  x,
  id.vars = "maxgap_bp",
  measure.vars = c(
    "n_multiloop_domains",
    "n_domains_ge5",
    "n_domains_ge10",
    "largest_domain_loops"
  ),
  variable.name = "Metric",
  value.name = "Value"
)

long[
  ,
  maxgap_kb := maxgap_bp / 1000
]

long[
  ,
  Metric := factor(
    Metric,
    levels = c(
      "n_multiloop_domains",
      "n_domains_ge5",
      "n_domains_ge10",
      "largest_domain_loops"
    ),
    labels = c(
      "Domains with ≥2 loops",
      "Domains with ≥5 loops",
      "Domains with ≥10 loops",
      "Largest domain"
    )
  )
]

p <- ggplot(
  long,
  aes(
    x = maxgap_kb,
    y = Value,
    group = Metric
  )
) +
  geom_line(
    linewidth = 0.6
  ) +
  geom_point(
    size = 1.8
  ) +
  facet_wrap(
    ~Metric,
    scales = "free_y",
    ncol = 2
  ) +
  geom_vline(
    xintercept = 20,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  labs(
    x = "Domain merge distance (kb)",
    y = NULL
  ) +
  theme_classic(
    base_size = 10
  )

ggsave(
  "output/supplemental_figure7/FigureS7K_domain_clustering_sensitivity.pdf",
  p,
  width = 5,
  height = 4,
  device = cairo_pdf
)

fwrite(
  x,
  "output/supplemental_figure7/source_data/FigureS7K_domain_clustering_sensitivity.tsv",
  sep = "\t"
)
