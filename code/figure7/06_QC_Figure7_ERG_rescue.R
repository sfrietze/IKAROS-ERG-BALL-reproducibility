#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

input_dir <- "data/figure7/D2MR73_ERG_rescue"
figure_dir <- "output/figure7/figures"
source_dir <- "output/figure7/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

x <- fread(file.path(input_dir, "D2MR73-expression-matrix.tsv"))
meta <- fread(file.path(input_dir, "D2MR73_metadata.tsv"))
mapping <- fread(file.path(input_dir, "D2MR73-mapping-stats-reads.csv"))

count_cols <- paste0(meta$sample_id, "_count")
cpm_cols <- paste0(meta$sample_id, "_cpm")

stopifnot(
  all(count_cols %in% names(x)),
  all(cpm_cols %in% names(x))
)

count_mat <- as.matrix(x[, ..count_cols])
cpm_mat <- as.matrix(x[, ..cpm_cols])

rownames(count_mat) <- x$gene_id
rownames(cpm_mat) <- x$gene_id

colnames(count_mat) <- meta$sample_id
colnames(cpm_mat) <- meta$sample_id

storage.mode(count_mat) <- "numeric"
storage.mode(cpm_mat) <- "numeric"

qc <- copy(meta)
qc[, quantified_count_sum := colSums(count_mat)]

setnames(mapping, names(mapping)[1], "mapping_sample_name")

mapping[, sample_number := as.integer(
  sub("^([0-9]+)_.*$", "\\1", mapping_sample_name)
)]

mapping[, sample_id := paste0("D2MR73_", sample_number)]

qc <- merge(
  qc,
  mapping[, .(
    sample_id,
    uniquely_mapped = `Uniquely Mapped`,
    multi_mapped = `Multi-mapped`,
    unmapped = Unmapped
  )],
  by = "sample_id",
  all.x = TRUE
)

qc[, total_reads := uniquely_mapped + multi_mapped + unmapped]
qc[, uniquely_mapped_percent := 100 * uniquely_mapped / total_reads]

setorder(qc, sample_number)

fwrite(
  qc,
  file.path(source_dir, "Figure7_ERG_rescue_sample_QC.tsv"),
  sep = "\t"
)

log_cpm <- log2(cpm_mat + 1)

gene_var <- apply(log_cpm, 1, var, na.rm = TRUE)

log_cpm <- log_cpm[
  is.finite(gene_var) & gene_var > 0,
  ,
  drop = FALSE
]

pca <- prcomp(
  t(log_cpm),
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
  meta,
  by = "sample_id",
  all.x = TRUE
)

setorder(pca_dt, sample_number)

fwrite(
  pca_dt,
  file.path(source_dir, "Figure7_ERG_rescue_PCA_coordinates.tsv"),
  sep = "\t"
)

condition_cols <- c(
  "control" = "#4D4D4D",
  "OHT_low" = "#9ECAE1",
  "OHT_high" = "#3182BD",
  "DOX" = "#991B1B",
  "DOX_OHT_low" = "#FCAE91",
  "DOX_OHT_high" = "#CB181D"
)

p <- ggplot(
  pca_dt,
  aes(
    x = PC1,
    y = PC2,
    color = condition,
    shape = factor(replicate),
    label = sample_number
  )
) +
  geom_point(size = 4) +
  geom_text_repel(
    size = 3.2,
    max.overlaps = Inf
  ) +
  scale_color_manual(values = condition_cols) +
  labs(
    x = sprintf("PC1 (%.1f%%)", pct[1]),
    y = sprintf("PC2 (%.1f%%)", pct[2]),
    color = NULL,
    shape = "Replicate"
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "right")

ggsave(
  file.path(figure_dir, "Figure7_ERG_rescue_PCA.pdf"),
  p,
  width = 6.5,
  height = 5.2,
  device = cairo_pdf
)

ggsave(
  file.path(figure_dir, "Figure7_ERG_rescue_PCA.png"),
  p,
  width = 6.5,
  height = 5.2,
  dpi = 300
)

cor_mat <- cor(
  log_cpm,
  method = "pearson",
  use = "pairwise.complete.obs"
)

cor_dt <- as.data.table(as.table(cor_mat))

setnames(
  cor_dt,
  c("sample1", "sample2", "correlation")
)

fwrite(
  cor_dt,
  file.path(source_dir, "Figure7_ERG_rescue_sample_correlations.tsv"),
  sep = "\t"
)

cat("\n===== D2MR73 QC =====\n")
cat("Samples:", nrow(meta), "\n")
cat("Genes:", nrow(x), "\n")

cat("\n===== LIBRARY / MAPPING QC =====\n")
print(
  qc[, .(
    sample_id,
    sample_number,
    condition,
    replicate,
    quantified_count_sum,
    uniquely_mapped,
    uniquely_mapped_percent
  )]
)

cat("\nQC complete.\n")
