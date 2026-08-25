#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/figure7/final/source_data/Figure7_IK1_ERG_gene_classification.tsv.gz"
outdir <- "output/figure7/final"
srcdir <- "output/figure7/final/source_data"

stopifnot(file.exists(infile))

x <- fread(infile)

keep_classes <- c(
  "IK1 down / ERG loss down / ERG rescue up",
  "IK1 up / ERG loss up / ERG rescue down",
  "Opposite IK1 down / ERG up / rescued down",
  "Opposite IK1 up / ERG down / rescued up",
  "ERG-specific down / rescued up",
  "ERG-specific up / rescued down"
)

d <- x[
  mechanistic_class %chin% keep_classes
]

cat("===== 79-GENE THREE-WAY CLASSES =====\n")
print(d[, .N, by = mechanistic_class][order(-N)])
cat("Total:", nrow(d), "\n")

stopifnot(nrow(d) == 79L)

d[
  ,
  class_label := factor(
    mechanistic_class,
    levels = keep_classes,
    labels = c(
      "IK1 down / ERG CRISPRi down / ERG rescue up",
      "IK1 up / ERG CRISPRi up / ERG rescue down",
      "IK1 down / ERG CRISPRi up / ERG rescue down",
      "IK1 up / ERG CRISPRi down / ERG rescue up",
      "IK1 NS / ERG CRISPRi down / ERG rescue up",
      "IK1 NS / ERG CRISPRi up / ERG rescue down"
    )
  )
]

plot_dt <- melt(
  d,
  id.vars = c(
    "gene_name",
    "class_label"
  ),
  measure.vars = c(
    "IK1_log2FC",
    "ERG_log2FC",
    "rescue_high_log2FC"
  ),
  variable.name = "comparison",
  value.name = "log2FC"
)

plot_dt[
  ,
  comparison := factor(
    comparison,
    levels = c(
      "IK1_log2FC",
      "ERG_log2FC",
      "rescue_high_log2FC"
    ),
    labels = c(
      "IK1",
      "ERG CRISPRi",
      "ERG rescue high"
    )
  )
]

## Order genes within each class by IK1 effect size
gene_order <- d[
  order(
    class_label,
    IK1_log2FC
  ),
  gene_name
]

plot_dt[
  ,
  gene_name := factor(
    gene_name,
    levels = rev(gene_order)
  )
]

p <- ggplot(
  plot_dt,
  aes(
    x = comparison,
    y = gene_name,
    fill = log2FC
  )
) +
  geom_tile() +
  facet_grid(
    class_label ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_gradient2(
    low = "#3B4CC0",
    mid = "white",
    high = "#B40426",
    midpoint = 0,
    limits = c(-5, 5),
    oob = scales::squish,
    name = "log2FC"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(
    base_size = 10
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.ticks = element_blank(),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 90,
      face = "bold"
    ),
    panel.spacing.y = grid::unit(0.08, "lines"),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7G_79gene_IK1_ERG_threeway_heatmap.pdf"
  ),
  p,
  width = 4.1,
  height = 8.8,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7G_79gene_IK1_ERG_threeway_heatmap.png"
  ),
  p,
  width = 4.1,
  height = 8.8,
  dpi = 400,
  bg = "white"
)

fwrite(
  d,
  file.path(
    srcdir,
    "Figure7G_79gene_IK1_ERG_threeway_heatmap.tsv"
  ),
  sep = "\t"
)

cat("\nWrote 79-gene heatmap.\n")
