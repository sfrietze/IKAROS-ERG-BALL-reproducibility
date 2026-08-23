#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

counts_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_normalized_counts.tsv.gz"
)

qc_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_sample_QC.tsv"
)

integration_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_IK1_ERG_CRISPRi_ERG_rescue_integration.tsv.gz"
)

outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

counts <- fread(counts_file, check.names = FALSE)
qc <- fread(qc_file)
integ <- fread(integration_file)

genes <- integ[
  module == "ERG-dependent IK1-down" &
    rescue_high_log2FC > 0 &
    !is.na(rescue_high_padj) &
    rescue_high_padj < 0.05,
  .(
    gene_name,
    IK1_log2FC,
    IK1_padj,
    ERG_log2FC,
    ERG_padj,
    rescue_low_log2FC,
    rescue_low_padj,
    rescue_high_log2FC,
    rescue_high_padj
  )
]

setorder(
  genes,
  -rescue_high_log2FC
)

cat(
  "High-dose significantly rescued genes:",
  nrow(genes),
  "\n"
)

stopifnot(nrow(genes) == 23)

sample_cols <- setdiff(
  names(counts),
  c("gene_id", "gene_name", "gene_biotype")
)

setorder(qc, sample_number)

stopifnot(length(sample_cols) == nrow(qc))

sample_map <- data.table(
  count_column = sample_cols,
  sample_id = qc$sample_id,
  replicate = qc$replicate,
  condition = qc$condition
)

d <- counts[
  gene_name %in% genes$gene_name
]

stopifnot(uniqueN(d$gene_name) == nrow(genes))

long <- melt(
  d,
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

plot_dt[
  ,
  gene_name := factor(
    gene_name,
    levels = rev(genes$gene_name)
  )
]

plot_dt[
  ,
  condition := factor(
    condition,
    levels = condition_labels
  )
]

fwrite(
  genes,
  file.path(
    srcdir,
    "Figure7H_highdose_rescued_ERG_module_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  plot_dt,
  file.path(
    srcdir,
    "Figure7H_highdose_rescued_ERG_module_heatmap.tsv"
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
    linewidth = 0.3
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D94841",
    midpoint = 0,
    limits = c(-2.5, 2.5),
    name = "Row z-score"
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
      size = 10,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 9,
      color = "black"
    ),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.7
    ),
    legend.position = "right"
  )

ggsave(
  file.path(
    outdir,
    "Figure7H_highdose_rescued_ERG_module_heatmap.pdf"
  ),
  p,
  width = 5.4,
  height = 5.8,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7H_highdose_rescued_ERG_module_heatmap.png"
  ),
  p,
  width = 5.4,
  height = 5.8,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("\n===== RESCUED GENES =====\n")
print(
  genes[
    ,
    .(
      gene_name,
      IK1_log2FC,
      ERG_log2FC,
      rescue_low_log2FC,
      rescue_high_log2FC,
      rescue_high_padj
    )
  ]
)
