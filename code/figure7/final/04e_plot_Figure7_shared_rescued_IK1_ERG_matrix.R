#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

d <- fread(infile)

x <- d[
  (
    IK1_ERG_class == "Concordant down" |
    IK1_ERG_class == "Concordant up"
  ) &
  rescue_high_expected == TRUE
]

x[
  ,
  group := fifelse(
    IK1_ERG_class == "Concordant down",
    "Concordant down, reversed (n=23)",
    "Concordant up, reversed (n=15)"
  )
]

x[
  ,
  group := factor(
    group,
    levels = c(
      "Concordant down, reversed (n=23)",
      "Concordant up, reversed (n=15)"
    )
  )
]

## order genes within each class
down <- x[
  IK1_ERG_class == "Concordant down"
][order(-rescue_high_log2FC)]

up <- x[
  IK1_ERG_class == "Concordant up"
][order(rescue_high_log2FC)]

gene_order <- c(
  down$gene_name,
  up$gene_name
)

plot_dt <- rbindlist(
  list(
    x[, .(
      gene_name,
      group,
      comparison = "IK1",
      value = IK1_log2FC
    )],
    x[, .(
      gene_name,
      group,
      comparison = "ERG CRISPRi",
      value = ERG_log2FC
    )],
    x[, .(
      gene_name,
      group,
      comparison = "ERG restoration",
      value = rescue_high_log2FC
    )]
  )
)

plot_dt[
  ,
  gene_name := factor(
    gene_name,
    levels = rev(gene_order)
  )
]

plot_dt[
  ,
  comparison := factor(
    comparison,
    levels = c(
      "IK1",
      "ERG CRISPRi",
      "ERG restoration"
    )
  )
]

lim <- 5

plot_dt[
  ,
  value_plot := pmax(
    pmin(value, lim),
    -lim
  )
]

fwrite(
  plot_dt,
  file.path(
    srcdir,
    "Figure7G_ERG_dependent_IKAROS_response_heatmap.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  plot_dt,
  aes(
    x = comparison,
    y = gene_name,
    fill = value_plot
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.25
  ) +
  facet_grid(
    group ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D94841",
    midpoint = 0,
    limits = c(-lim, lim),
    name = "log2FC"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      color = "black",
      size = 10
    ),
    axis.text.y = element_text(
      color = "black",
      size = 7.5
    ),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 9.5
    ),
    panel.spacing.y = grid::unit(
      0.3,
      "lines"
    ),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),
    legend.position = "right"
  )

ggsave(
  file.path(
    outdir,
    "Figure7G_ERG_dependent_IKAROS_response_heatmap.pdf"
  ),
  p,
  width = 5.4,
  height = 7.5,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7G_ERG_dependent_IKAROS_response_heatmap.png"
  ),
  p,
  width = 5.4,
  height = 7.5,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("\nConcordant down, reversed:", down[, .N], "\n")
cat("Concordant up, reversed:", up[, .N], "\n")
cat("Total:", nrow(x), "\n")
