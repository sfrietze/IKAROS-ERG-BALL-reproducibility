#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

input_dir <- "data/figure7/M72NNN_ERG_CRISPRi"
figure_dir <- "output/figure7/figures"
source_dir <- "output/figure7/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

expr_file <- file.path(
  input_dir,
  "M72NNN-expression-matrix.tsv"
)

metadata_file <- file.path(
  input_dir,
  "M72NNN_metadata.tsv"
)

mapping_file <- file.path(
  input_dir,
  "M72NNN-mapping-stats-reads.csv"
)

x <- fread(expr_file)
meta <- fread(metadata_file)
mapping <- fread(mapping_file)

stopifnot(nrow(meta) == 16L)

## ------------------------------------------------------------
## Expression matrices
## ------------------------------------------------------------

count_cols <- grep(
  "_count$",
  names(x),
  value = TRUE
)

cpm_cols <- grep(
  "_cpm$",
  names(x),
  value = TRUE
)

stopifnot(
  length(count_cols) == 16L,
  length(cpm_cols) == 16L
)

count_ids <- sub(
  "_count$",
  "",
  count_cols
)

cpm_ids <- sub(
  "_cpm$",
  "",
  cpm_cols
)

stopifnot(
  setequal(count_ids, meta$sample_id),
  setequal(cpm_ids, meta$sample_id)
)

count_mat <- as.matrix(
  x[, ..count_cols]
)

cpm_mat <- as.matrix(
  x[, ..cpm_cols]
)

rownames(count_mat) <- x$gene_id
rownames(cpm_mat) <- x$gene_id

colnames(count_mat) <- count_ids
colnames(cpm_mat) <- cpm_ids

storage.mode(count_mat) <- "numeric"
storage.mode(cpm_mat) <- "numeric"

count_mat <- count_mat[
  ,
  meta$sample_id,
  drop = FALSE
]

cpm_mat <- cpm_mat[
  ,
  meta$sample_id,
  drop = FALSE
]

## ------------------------------------------------------------
## Library-size QC
## ------------------------------------------------------------

library_dt <- data.table(
  sample_id = colnames(count_mat),
  quantified_count_sum = colSums(
    count_mat,
    na.rm = TRUE
  )
)

## Mapping table first column contains original sample name.
setnames(
  mapping,
  names(mapping)[1],
  "mapping_sample_name"
)

mapping[
  ,
  sample_number := as.integer(
    sub(
      "^([0-9]+)_.*$",
      "\\1",
      mapping_sample_name
    )
  )
]

mapping[
  ,
  sample_id := paste0(
    "M72NNN_",
    sample_number
  )
]

qc_dt <- merge(
  meta,
  library_dt,
  by = "sample_id",
  all.x = TRUE
)

qc_dt <- merge(
  qc_dt,
  mapping[
    ,
    .(
      sample_id,
      uniquely_mapped = `Uniquely Mapped`,
      multi_mapped = `Multi-mapped`,
      unmapped = Unmapped
    )
  ],
  by = "sample_id",
  all.x = TRUE
)

qc_dt[
  ,
  total_mapping_reads :=
    uniquely_mapped +
    multi_mapped +
    unmapped
]

qc_dt[
  ,
  uniquely_mapped_percent :=
    100 *
    uniquely_mapped /
    total_mapping_reads
]

setorder(
  qc_dt,
  sample_number
)

fwrite(
  qc_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_sample_QC.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## PCA from supplied CPM matrix
## ------------------------------------------------------------

log_cpm <- log2(
  cpm_mat + 1
)

gene_var <- apply(
  log_cpm,
  1,
  var,
  na.rm = TRUE
)

log_cpm <- log_cpm[
  is.finite(gene_var) &
    gene_var > 0,
  ,
  drop = FALSE
]

pca <- prcomp(
  t(log_cpm),
  center = TRUE,
  scale. = FALSE
)

pct <- 100 *
  summary(pca)$importance[
    2,
    1:2
  ]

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

setorder(
  pca_dt,
  sample_number
)

fwrite(
  pca_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_PCA_all_samples.tsv"
  ),
  sep = "\t"
)

p_all <- ggplot(
  pca_dt,
  aes(
    x = PC1,
    y = PC2,
    color = cell_line,
    shape = condition,
    label = sample_number
  )
) +
  geom_point(
    size = 3.6
  ) +
  geom_text_repel(
    size = 3.2,
    max.overlaps = Inf
  ) +
  labs(
    title = "All M72NNN samples",
    x = sprintf(
      "PC1 (%.1f%%)",
      pct[1]
    ),
    y = sprintf(
      "PC2 (%.1f%%)",
      pct[2]
    ),
    color = "Cell line",
    shape = "Condition"
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_PCA_all_samples.pdf"
  ),
  p_all,
  width = 6.2,
  height = 5.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_PCA_all_samples.png"
  ),
  p_all,
  width = 6.2,
  height = 5.2,
  dpi = 300
)

## ------------------------------------------------------------
## PDX2-only PCA
## ------------------------------------------------------------

pdx_ids <- meta[
  cell_line == "PDX2",
  sample_id
]

pdx_log <- log_cpm[
  ,
  pdx_ids,
  drop = FALSE
]

pdx_pca <- prcomp(
  t(pdx_log),
  center = TRUE,
  scale. = FALSE
)

pdx_pct <- 100 *
  summary(pdx_pca)$importance[
    2,
    1:2
  ]

pdx_pca_dt <- data.table(
  sample_id = rownames(pdx_pca$x),
  PC1 = pdx_pca$x[, 1],
  PC2 = pdx_pca$x[, 2]
)

pdx_pca_dt <- merge(
  pdx_pca_dt,
  meta,
  by = "sample_id",
  all.x = TRUE
)

fwrite(
  pdx_pca_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_PCA_PDX2.tsv"
  ),
  sep = "\t"
)

p_pdx <- ggplot(
  pdx_pca_dt,
  aes(
    x = PC1,
    y = PC2,
    color = factor(replicate),
    shape = condition,
    label = paste0(
      sample_number,
      ": ",
      guide
    )
  )
) +
  geom_point(
    size = 3.6
  ) +
  geom_text_repel(
    size = 3.0,
    max.overlaps = Inf
  ) +
  labs(
    title = "PDX2 samples",
    x = sprintf(
      "PC1 (%.1f%%)",
      pdx_pct[1]
    ),
    y = sprintf(
      "PC2 (%.1f%%)",
      pdx_pct[2]
    ),
    color = "Replicate",
    shape = "Condition"
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_PCA_PDX2.pdf"
  ),
  p_pdx,
  width = 6.4,
  height = 5.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_PCA_PDX2.png"
  ),
  p_pdx,
  width = 6.4,
  height = 5.2,
  dpi = 300
)

## ------------------------------------------------------------
## Primary balanced PDX2 rep1/rep2 PCA
## ------------------------------------------------------------

primary_ids <- meta[
  primary_analysis == "yes",
  sample_id
]

stopifnot(
  length(primary_ids) == 8L
)

primary_log <- log_cpm[
  ,
  primary_ids,
  drop = FALSE
]

primary_pca <- prcomp(
  t(primary_log),
  center = TRUE,
  scale. = FALSE
)

primary_pct <- 100 *
  summary(primary_pca)$importance[
    2,
    1:2
  ]

primary_pc1_pct <- unname(primary_pct[1])
primary_pc2_pct <- unname(primary_pct[2])

primary_pca_dt <- data.table(
  sample_id = rownames(primary_pca$x),
  PC1 = primary_pca$x[, 1],
  PC2 = primary_pca$x[, 2]
)

primary_pca_dt <- merge(
  primary_pca_dt,
  meta,
  by = "sample_id",
  all.x = TRUE
)

primary_pca_dt[, PC1_variance_percent := primary_pc1_pct]
primary_pca_dt[, PC2_variance_percent := primary_pc2_pct]

fwrite(
  primary_pca_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_PCA_primary_PDX2_rep1_rep2.tsv"
  ),
  sep = "\t"
)

p_primary <- ggplot(
  primary_pca_dt,
  aes(
    x = PC1,
    y = PC2,
    color = guide,
    shape = factor(replicate),
    label = sample_number
  )
) +
  geom_point(
    size = 3.8
  ) +
  geom_text_repel(
    size = 3.2,
    max.overlaps = Inf
  ) +
  labs(
    title = "PDX2 rep1/rep2",
    x = sprintf(
      "PC1 (%.1f%%)",
      primary_pct[1]
    ),
    y = sprintf(
      "PC2 (%.1f%%)",
      primary_pct[2]
    ),
    color = "Guide",
    shape = "Replicate"
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_PCA_primary_PDX2_rep1_rep2.pdf"
  ),
  p_primary,
  width = 5.8,
  height = 5.0,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_PCA_primary_PDX2_rep1_rep2.png"
  ),
  p_primary,
  width = 5.8,
  height = 5.0,
  dpi = 300
)

## ------------------------------------------------------------
## Sample correlation
## ------------------------------------------------------------

cor_mat <- cor(
  log_cpm,
  method = "pearson",
  use = "pairwise.complete.obs"
)

cor_dt <- as.data.table(
  as.table(cor_mat)
)

setnames(
  cor_dt,
  c(
    "sample1",
    "sample2",
    "correlation"
  )
)

fwrite(
  cor_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_sample_correlations.tsv"
  ),
  sep = "\t"
)

p_cor <- ggplot(
  cor_dt,
  aes(
    x = sample1,
    y = sample2,
    fill = correlation
  )
) +
  geom_tile() +
  coord_equal() +
  labs(
    x = NULL,
    y = NULL,
    fill = "Pearson r"
  ) +
  theme_classic(
    base_size = 9
  ) +
  theme(
    axis.text.x = element_text(
      angle = 90,
      vjust = 0.5,
      hjust = 1
    )
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_sample_correlation.pdf"
  ),
  p_cor,
  width = 7.5,
  height = 7.0,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_sample_correlation.png"
  ),
  p_cor,
  width = 7.5,
  height = 7.0,
  dpi = 300
)

## ------------------------------------------------------------
## ERG expression across all samples
## ------------------------------------------------------------

erg_rows <- which(
  x$gene_name == "ERG"
)

stopifnot(
  length(erg_rows) == 1L
)

erg_count <- count_mat[
  erg_rows,
  ,
  drop = TRUE
]

erg_cpm <- cpm_mat[
  erg_rows,
  ,
  drop = TRUE
]

erg_dt <- data.table(
  sample_id = names(erg_count),
  ERG_count = as.numeric(
    erg_count
  ),
  ERG_CPM = as.numeric(
    erg_cpm
  )
)

erg_dt <- merge(
  erg_dt,
  meta,
  by = "sample_id",
  all.x = TRUE
)

setorder(
  erg_dt,
  sample_number
)

fwrite(
  erg_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ERG_expression_all_samples.tsv"
  ),
  sep = "\t"
)

p_erg <- ggplot(
  erg_dt,
  aes(
    x = factor(sample_number),
    y = ERG_CPM,
    fill = guide
  )
) +
  geom_col(
    color = "black",
    linewidth = 0.3
  ) +
  facet_grid(
    ~cell_line,
    scales = "free_x",
    space = "free_x"
  ) +
  labs(
    x = "Sample number",
    y = "ERG CPM",
    fill = "Guide"
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_ERG_expression_all_samples.pdf"
  ),
  p_erg,
  width = 8.0,
  height = 4.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_ERG_expression_all_samples.png"
  ),
  p_erg,
  width = 8.0,
  height = 4.2,
  dpi = 300
)

## ------------------------------------------------------------
## Library-size plot
## ------------------------------------------------------------

p_lib <- ggplot(
  qc_dt,
  aes(
    x = factor(sample_number),
    y = quantified_count_sum / 1e6,
    fill = qc_flag_vendor
  )
) +
  geom_col(
    color = "black",
    linewidth = 0.3
  ) +
  facet_grid(
    ~cell_line,
    scales = "free_x",
    space = "free_x"
  ) +
  labs(
    x = "Sample number",
    y = "Quantified counts (millions)",
    fill = "Vendor QC flag"
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_library_sizes.pdf"
  ),
  p_lib,
  width = 8.0,
  height = 4.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_library_sizes.png"
  ),
  p_lib,
  width = 8.0,
  height = 4.2,
  dpi = 300
)

## ------------------------------------------------------------
## Console summary
## ------------------------------------------------------------

cat("\n===== M72NNN QC SUMMARY =====\n")

cat(
  "Genes:",
  nrow(x),
  "\n"
)

cat(
  "Samples:",
  nrow(meta),
  "\n"
)

cat(
  "PDX2 samples:",
  sum(meta$cell_line == "PDX2"),
  "\n"
)

cat(
  "TOM1 samples:",
  sum(meta$cell_line == "TOM1"),
  "\n"
)

cat(
  "Primary PDX2 rep1/rep2 samples:",
  length(primary_ids),
  "\n"
)

cat("\n===== VENDOR-FLAGGED SAMPLES =====\n")

print(
  qc_dt[
    qc_flag_vendor != "pass",
    .(
      sample_id,
      sample_number,
      original_name,
      quantified_count_sum,
      uniquely_mapped,
      qc_flag_vendor
    )
  ]
)

cat("\n===== ERG EXPRESSION =====\n")

print(
  erg_dt[
    ,
    .(
      sample_id,
      original_name,
      cell_line,
      guide,
      replicate,
      ERG_count,
      ERG_CPM
    )
  ]
)

cat("\nQC outputs written to:\n")
cat("  ", figure_dir, "\n", sep = "")
cat("  ", source_dir, "\n", sep = "")
