#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
})

input_dir <- "data/figure8/D2MR73_ERG_rescue"
source_dir <- "output/supplemental_figure10/source_data"
figure_dir <- "output/supplemental_figure10"

dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

x <- fread(file.path(input_dir, "D2MR73-expression-matrix.tsv"))
meta <- fread(file.path(input_dir, "D2MR73_metadata.tsv"))

setorder(meta, sample_number)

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
  "4OHT low",
  "4OHT high",
  "DOX",
  "DOX + 4OHT low",
  "DOX + 4OHT high"
)

condition_cols <- c(
  "control" = "#555555",
  "OHT_low" = "#A6CEE3",
  "OHT_high" = "#1F78B4",
  "DOX" = "#B2182B",
  "DOX_OHT_low" = "#F4A582",
  "DOX_OHT_high" = "#CA0020"
)

meta[, condition := factor(condition, levels = condition_levels)]

count_cols <- paste0(meta$sample_id, "_count")
count_mat <- as.matrix(x[, ..count_cols])

rownames(count_mat) <- x$gene_id
colnames(count_mat) <- meta$sample_id

count_mat <- round(count_mat)
storage.mode(count_mat) <- "integer"

keep <- rowSums(count_mat >= 10) >= 2
count_mat <- count_mat[keep, , drop = FALSE]

coldata <- data.frame(
  row.names = meta$sample_id,
  replicate = factor(meta$replicate),
  condition = meta$condition
)

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = coldata,
  design = ~ replicate + condition
)

dds <- DESeq(dds, quiet = TRUE)

vsd <- vst(dds, blind = FALSE)

pca <- prcomp(
  t(assay(vsd)),
  center = TRUE,
  scale. = FALSE
)

pct <- 100 * summary(pca)$importance[2, 1:2]

pca_dt <- data.table(
  sample_id = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

pca_dt <- merge(
  pca_dt,
  meta[, .(
    sample_id,
    sample_number,
    condition,
    replicate
  )],
  by = "sample_id"
)

setorder(pca_dt, sample_number)

fwrite(
  pca_dt,
  file.path(
    source_dir,
    "FigureS10L_ERG_restoration_PCA.tsv"
  ),
  sep = "\t"
)

p_pca <- ggplot(
  pca_dt,
  aes(
    PC1,
    PC2,
    color = condition
  )
) +
  geom_point(size = 4) +
  scale_color_manual(
    values = condition_cols,
    breaks = condition_levels,
    labels = condition_labels
  ) +
  labs(
    x = sprintf("PC1 (%.1f%%)", pct[1]),
    y = sprintf("PC2 (%.1f%%)", pct[2]),
    color = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "right"
  )


ggsave(
  file.path(
    figure_dir,
    "FigureS10L_ERG_restoration_PCA.pdf"
  ),
  p_pca,
  width = 6.5,
  height = 5.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "FigureS10L_ERG_restoration_PCA.png"
  ),
  p_pca,
  width = 6.5,
  height = 5.2,
  dpi = 300
)

cat("Wrote Figure S10L ERG restoration PCA\n")
