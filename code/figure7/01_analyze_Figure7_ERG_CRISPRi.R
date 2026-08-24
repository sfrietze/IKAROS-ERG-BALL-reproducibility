#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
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

x <- fread(expr_file)
meta <- fread(metadata_file)

primary <- meta[
  primary_analysis == "yes"
]

stopifnot(nrow(primary) == 8L)

count_cols <- paste0(
  primary$sample_id,
  "_count"
)

stopifnot(all(count_cols %in% names(x)))

counts <- as.matrix(
  x[, ..count_cols]
)

rownames(counts) <- x$gene_id
colnames(counts) <- primary$sample_id

counts <- round(counts)
storage.mode(counts) <- "integer"

coldata <- data.frame(
  row.names = primary$sample_id,
  replicate = factor(primary$replicate),
  condition = factor(
    primary$condition,
    levels = c("control", "ERG_CRISPRi")
  ),
  guide = factor(primary$guide)
)

stopifnot(
  identical(
    colnames(counts),
    rownames(coldata)
  )
)

keep <- rowSums(counts >= 10) >= 2
counts_filt <- counts[keep, , drop = FALSE]

dds <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData = coldata,
  design = ~ replicate + condition
)

dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c(
    "condition",
    "ERG_CRISPRi",
    "control"
  ),
  alpha = 0.05
)

res_dt <- as.data.table(
  as.data.frame(res),
  keep.rownames = "gene_id"
)

anno <- unique(
  x[, .(
    gene_id,
    gene_name,
    gene_biotype
  )]
)

res_dt <- merge(
  res_dt,
  anno,
  by = "gene_id",
  all.x = TRUE
)

setcolorder(
  res_dt,
  c(
    "gene_id",
    "gene_name",
    "gene_biotype",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
  )
)

res_dt[
  ,
  significant := !is.na(padj) &
    padj < 0.05 &
    abs(log2FoldChange) > 1
]

res_dt[, abs_log2FoldChange := abs(log2FoldChange)]

setorder(
  res_dt,
  padj,
  -abs_log2FoldChange,
  na.last = TRUE
)

res_dt[, abs_log2FoldChange := NULL]

fwrite(
  res_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_results.tsv.gz"
  ),
  sep = "\t"
)

vsd <- vst(
  dds,
  blind = TRUE
)

pca <- prcomp(
  t(assay(vsd)),
  center = TRUE,
  scale. = FALSE
)

pct <- 100 *
  summary(pca)$importance[2, 1:2]

pca_dt <- data.table(
  sample_id = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

pca_dt <- merge(
  pca_dt,
  primary,
  by = "sample_id",
  all.x = TRUE
)

fwrite(
  pca_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_PCA_coordinates.tsv"
  ),
  sep = "\t"
)

p_pca <- ggplot(
  pca_dt,
  aes(
    x = PC1,
    y = PC2,
    color = condition,
    shape = guide,
    label = original_name
  )
) +
  geom_point(size = 3.5) +
  geom_text_repel(
    size = 3,
    max.overlaps = Inf
  ) +
  labs(
    x = sprintf(
      "PC1 (%.1f%%)",
      pct[1]
    ),
    y = sprintf(
      "PC2 (%.1f%%)",
      pct[2]
    ),
    color = NULL,
    shape = NULL
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_PCA.pdf"
  ),
  p_pca,
  width = 5.5,
  height = 4.8,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_PCA.png"
  ),
  p_pca,
  width = 5.5,
  height = 4.8,
  dpi = 300
)

erg_id <- x[
  gene_name == "ERG",
  unique(gene_id)
]

stopifnot(length(erg_id) == 1L)

erg_norm <- counts(
  dds,
  normalized = TRUE
)[erg_id, ]

erg_dt <- data.table(
  sample_id = names(erg_norm),
  normalized_count = as.numeric(erg_norm)
)

erg_dt <- merge(
  erg_dt,
  primary,
  by = "sample_id",
  all.x = TRUE
)

fwrite(
  erg_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ERG_expression.tsv"
  ),
  sep = "\t"
)

p_erg <- ggplot(
  erg_dt,
  aes(
    x = guide,
    y = normalized_count,
    color = condition
  )
) +
  geom_point(
    size = 3,
    position = position_jitter(
      width = 0.08,
      height = 0
    )
  ) +
  scale_y_log10() +
  labs(
    x = NULL,
    y = "ERG normalized count",
    color = NULL
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_ERG_expression.pdf"
  ),
  p_erg,
  width = 4.6,
  height = 4.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_ERG_expression.png"
  ),
  p_erg,
  width = 4.6,
  height = 4.2,
  dpi = 300
)

cat("Primary samples:", nrow(primary), "\n")
cat("Genes retained:", nrow(dds), "\n")

cat(
  "Significant DEGs (padj < 0.05, |log2FC| > 1):",
  sum(res_dt$significant, na.rm = TRUE),
  "\n"
)

cat("\nERG DESeq2 result:\n")

print(
  res_dt[
    gene_name == "ERG"
  ]
)

cat("\nSaved Figure 7 CRISPRi outputs\n")
