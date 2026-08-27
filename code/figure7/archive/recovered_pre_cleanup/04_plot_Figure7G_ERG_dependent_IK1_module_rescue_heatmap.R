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

module <- integ[
  module == "ERG-dependent IK1-down",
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

stopifnot(nrow(module) == 85)

sample_cols <- setdiff(
  names(counts),
  c("gene_id", "gene_name", "gene_biotype")
)

setorder(qc, sample_number)

if (length(sample_cols) != nrow(qc)) {
  stop(
    "Normalized-count columns: ", length(sample_cols),
    "; QC samples: ", nrow(qc)
  )
}

sample_map <- data.table(
  count_column = sample_cols,
  sample_id = qc$sample_id,
  sample_number = qc$sample_number,
  replicate = qc$replicate,
  condition = qc$condition
)

cat("\n===== SAMPLE COLUMN MAP =====\n")
print(sample_map)

d <- counts[
  gene_name %in% module$gene_name
]

if (uniqueN(d$gene_name) != 85) {
  missing <- setdiff(module$gene_name, d$gene_name)

  stop(
    "Module genes absent from normalized counts: ",
    paste(missing, collapse = ", ")
  )
}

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

expr_cols <- condition_labels

expr <- as.matrix(
  wide[
    ,
    ..expr_cols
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

zlong <- melt(
  zdt,
  id.vars = "gene_name",
  variable.name = "condition",
  value.name = "zscore"
)

zlong <- merge(
  zlong,
  module,
  by = "gene_name",
  all.x = TRUE
)

gene_order <- module[
  order(
    -rescue_high_log2FC,
    -rescue_low_log2FC
  ),
  gene_name
]

zlong[
  ,
  gene_name := factor(
    gene_name,
    levels = rev(gene_order)
  )
]

zlong[
  ,
  condition := factor(
    condition,
    levels = condition_labels
  )
]

label_genes <- c(
  "EMP1",
  "IL6R",
  "GNG11",
  "ECM1",
  "ITGA6",
  "CTHRC1",
  "CD34",
  "NRP1"
)

fwrite(
  sample_map,
  file.path(
    srcdir,
    "Figure7G_ERG_rescue_sample_map.tsv"
  ),
  sep = "\t"
)

fwrite(
  zlong,
  file.path(
    srcdir,
    "Figure7G_ERG_dependent_IK1_module_rescue_heatmap.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  zlong,
  aes(
    x = condition,
    y = gene_name,
    fill = zscore
  )
) +
  geom_tile() +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D94841",
    midpoint = 0,
    limits = c(-2.5, 2.5),
    name = "Row z-score"
  ) +
  scale_y_discrete(
    labels = function(x) {
      ifelse(
        x %in% label_genes,
        x,
        ""
      )
    }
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
      size = 8.5,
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
    "Figure7G_ERG_dependent_IK1_module_rescue_heatmap.pdf"
  ),
  p,
  width = 5.5,
  height = 7.2,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7G_ERG_dependent_IK1_module_rescue_heatmap.png"
  ),
  p,
  width = 5.5,
  height = 7.2,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("\nGenes plotted:", uniqueN(zlong$gene_name), "\n")
cat(
  "Positive rescue low:",
  module[rescue_low_log2FC > 0, .N],
  "/ 85\n"
)
cat(
  "Positive rescue high:",
  module[rescue_high_log2FC > 0, .N],
  "/ 85\n"
)
