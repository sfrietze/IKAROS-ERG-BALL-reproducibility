#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

class_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

counts_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_normalized_counts.tsv.gz"
)

qc_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_sample_QC.tsv"
)

outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

dclass <- fread(class_file)
counts <- fread(counts_file, check.names = FALSE)
qc <- fread(qc_file)

keep_classes <- c(
  "IK1 down / ERG loss down / ERG rescue up",
  "IK1 up / ERG loss up / ERG rescue down",
  "ERG-specific down / rescued up",
  "ERG-specific up / rescued down"
)

genes <- dclass[
  mechanistic_class %in% keep_classes,
  .(
    gene_name,
    IK1_log2FC,
    IK1_padj,
    ERG_log2FC,
    ERG_padj,
    rescue_low_log2FC,
    rescue_low_padj,
    rescue_high_log2FC,
    rescue_high_padj,
    IK1_ERG_class,
    mechanistic_class
  )
]

cat("\n===== FOUR-CLASS GENE COUNTS =====\n")
print(
  genes[
    ,
    .N,
    by = mechanistic_class
  ][order(match(mechanistic_class, keep_classes))]
)

stopifnot(nrow(genes) == 72)

sample_cols <- setdiff(
  names(counts),
  c("gene_id", "gene_name", "gene_biotype")
)

setorder(qc, sample_number)

stopifnot(length(sample_cols) == nrow(qc))

sample_map <- data.table(
  count_column = sample_cols,
  sample_id = qc$sample_id,
  sample_number = qc$sample_number,
  replicate = qc$replicate,
  condition = qc$condition
)

x <- counts[
  gene_name %in% genes$gene_name
]

if (uniqueN(x$gene_name) != 72) {
  missing <- setdiff(
    genes$gene_name,
    unique(x$gene_name)
  )

  stop(
    "Missing genes from normalized counts: ",
    paste(missing, collapse = ", ")
  )
}

long <- melt(
  x,
  id.vars = c(
    "gene_id",
    "gene_name",
    "gene_biotype"
  ),
  measure.vars = sample_cols,
  variable.name = "count_column",
  value.name = "normalized_count"
)

long <- merge(
  long,
  sample_map,
  by = "count_column",
  all.x = TRUE,
  sort = FALSE
)

stopifnot(!anyNA(long$condition))

condition_levels <- c(
  "control",
  "OHT_low",
  "OHT_high",
  "DOX",
  "DOX_OHT_low",
  "DOX_OHT_high"
)

condition_labels <- c(
  "Control",
  "OHT low",
  "OHT high",
  "DOX",
  "DOX + OHT low",
  "DOX + OHT high"
)

means <- long[
  ,
  .(
    mean_normalized_count = mean(
      normalized_count,
      na.rm = TRUE
    )
  ),
  by = .(
    gene_name,
    condition
  )
]

means[
  ,
  condition := factor(
    condition,
    levels = condition_levels,
    labels = condition_labels
  )
]

wide <- dcast(
  means,
  gene_name ~ condition,
  value.var = "mean_normalized_count"
)

expr <- as.matrix(
  wide[
    ,
    ..condition_labels
  ]
)

rownames(expr) <- wide$gene_name

log_expr <- log2(expr + 1)

z <- t(scale(t(log_expr)))
z[!is.finite(z)] <- 0
z[z > 2.5] <- 2.5
z[z < -2.5] <- -2.5

zdt <- as.data.table(
  z,
  keep.rownames = "gene_name"
)

plot_dt <- melt(
  zdt,
  id.vars = "gene_name",
  variable.name = "condition",
  value.name = "zscore"
)

plot_dt <- merge(
  plot_dt,
  genes,
  by = "gene_name",
  all.x = TRUE,
  sort = FALSE
)

class_labels <- c(
  "IK1 down / ERG loss down / ERG rescue up" =
    "Shared down (n=23)",
  "IK1 up / ERG loss up / ERG rescue down" =
    "Shared up (n=15)",
  "ERG-specific down / rescued up" =
    "ERG-specific down (n=21)",
  "ERG-specific up / rescued down" =
    "ERG-specific up (n=13)"
)

plot_dt[
  ,
  class_label := class_labels[mechanistic_class]
]

plot_dt[
  ,
  class_label := factor(
    class_label,
    levels = unname(class_labels[keep_classes])
  )
]

gene_order <- rbindlist(
  lapply(
    keep_classes,
    function(cl) {

      g <- genes[
        mechanistic_class == cl
      ]

      if (grepl("rescue up", cl, fixed = TRUE)) {
        setorder(
          g,
          -rescue_high_log2FC,
          rescue_high_padj
        )
      } else {
        setorder(
          g,
          rescue_high_log2FC,
          rescue_high_padj
        )
      }

      g[
        ,
        .(
          gene_name,
          mechanistic_class
        )
      ]
    }
  )
)

gene_levels <- rev(
  gene_order$gene_name
)

plot_dt[
  ,
  gene_name := factor(
    gene_name,
    levels = gene_levels
  )
]

plot_dt[
  ,
  condition := factor(
    condition,
    levels = condition_labels
  )
]

label_genes <- c(
  "ITGA6",
  "IL6R",
  "EMP1",
  "GNG11",
  "ECM1",
  "CTHRC1",
  "CD34",
  "NRP1",
  "BACH2",
  "HRK",
  "CHI3L2",
  "ADA2",
  "IL7R",
  "LTB"
)

fwrite(
  genes,
  file.path(
    srcdir,
    "Figure7_ERG_fourclass_rescue_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  plot_dt,
  file.path(
    srcdir,
    "Figure7_ERG_fourclass_rescue_heatmap.tsv"
  ),
  sep = "\t"
)

fwrite(
  sample_map,
  file.path(
    srcdir,
    "Figure7_ERG_fourclass_rescue_sample_map.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  plot_dt,
  aes(
    x = condition,
    y = gene_name,
    fill = zscore
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.2
  ) +
  facet_grid(
    class_label ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D94841",
    midpoint = 0,
    limits = c(-2.5, 2.5),
    name = "Row z-score"
  ) +
  scale_y_discrete(
    labels = function(x) x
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
      size = 9.5,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 6.5,
      color = "black"
    ),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 9.5,
      hjust = 1
    ),
    panel.spacing.y = grid::unit(
      0.35,
      "lines"
    ),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),
    legend.position = "right",
    plot.margin = margin(6, 6, 6, 6)
  )

ggsave(
  file.path(
    outdir,
    "Figure7_ERG_fourclass_rescue_heatmap.pdf"
  ),
  p,
  width = 6.2,
  height = 10.0,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7_ERG_fourclass_rescue_heatmap.png"
  ),
  p,
  width = 6.2,
  height = 10.0,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("\n===== FINAL FOUR-CLASS COUNTS =====\n")
print(
  genes[
    ,
    .N,
    by = mechanistic_class
  ][order(match(mechanistic_class, keep_classes))]
)

cat("\nGenes plotted:", uniqueN(plot_dt$gene_name), "\n")
