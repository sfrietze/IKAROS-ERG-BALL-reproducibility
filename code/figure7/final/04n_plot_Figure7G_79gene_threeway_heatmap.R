#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/figure7/final/source_data/Figure7_IK1_ERG_gene_classification.tsv.gz"
annfile <- "output/figure7/final/source_data/Figure7G_79gene_regulatory_annotations.tsv"
outdir <- "output/figure7/final"
srcdir <- "output/figure7/final/source_data"

stopifnot(
  file.exists(infile),
  file.exists(annfile)
)

x <- fread(infile)
ann <- fread(annfile)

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
      "ERG-ERT2 OHT high"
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

## Regulatory annotations
ann_long <- melt(
  ann,
  id.vars = "gene_name",
  measure.vars = c(
    "ERG_peak",
    "IKAROS_peak",
    "DAR",
    "differential_HiChIP_loop"
  ),
  variable.name = "annotation",
  value.name = "present"
)

ann_long[
  ,
  annotation := factor(
    annotation,
    levels = c(
      "ERG_peak",
      "IKAROS_peak",
      "DAR",
      "differential_HiChIP_loop"
    ),
    labels = c(
      "ERG",
      "IKAROS",
      "DAR",
      "HiChIP loop"
    )
  )
]

ann_long[
  ,
  gene_name := factor(
    gene_name,
    levels = rev(gene_order)
  )
]

ann_long <- merge(
  ann_long,
  unique(d[, .(gene_name, class_label)]),
  by = "gene_name",
  all.x = TRUE
)

p <- ggplot(
  plot_dt,
  aes(
    x = as.numeric(comparison),
    y = gene_name,
    fill = log2FC
  )
) +
  geom_tile(
    width = 0.95
  ) +

  ## Narrow regulatory annotation tracks:
  ## light gray = absent; black = present
  geom_tile(
    data = ann_long,
    aes(
      x = 4 + (as.numeric(annotation) - 1) * 0.30,
      y = gene_name
    ),
    inherit.aes = FALSE,
    width = 0.22,
    fill = "grey92"
  ) +
  geom_tile(
    data = ann_long[present == TRUE],
    aes(
      x = 4 + (as.numeric(annotation) - 1) * 0.30,
      y = gene_name
    ),
    inherit.aes = FALSE,
    width = 0.22,
    fill = "black"
  ) +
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
  scale_x_continuous(
    breaks = c(
      1, 2, 3,
      4.00, 4.30, 4.60, 4.90
    ),
    labels = c(
      "IK1",
      "ERG CRISPRi",
      "ERG-ERT2 OHT high",
      "ERG",
      "IKAROS",
      "DAR",
      "HiChIP"
    ),
    limits = c(0.5, 5.05),
    expand = expansion(mult = c(0, 0))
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
  width = 4.4,
  height = 8.8,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7G_79gene_IK1_ERG_threeway_heatmap.png"
  ),
  p,
  width = 4.4,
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
