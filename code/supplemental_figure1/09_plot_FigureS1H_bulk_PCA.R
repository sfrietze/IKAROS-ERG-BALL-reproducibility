#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

rna_file <- "data/supplemental_figure1/S1H_bulk_PCA/RNA_normalized_counts.csv"
atac_file <- "data/supplemental_figure1/S1H_bulk_ATAC/bulk_9cell_featureCounts.txt.gz"

figure_dir <- "output/supplemental_figure1/figures"
source_dir <- "output/supplemental_figure1/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

status <- c(
  IAH8R = "WT",
  ICN1 = "WT",
  JFK10R = "WT",
  MXP2 = "WT",
  SF05 = "WT",
  LAX7 = "IK6",
  LAX7R = "IK6",
  MXP5 = "IK6",
  PDX2 = "IK6"
)

status_colors <- c(
  WT = "#1F4E79",
  IK6 = "#9ECAE1"
)

rna <- fread(rna_file)

gene_col <- names(rna)[1]
rna_mat <- as.matrix(rna[, -1, with = FALSE])
rownames(rna_mat) <- rna[[gene_col]]

storage.mode(rna_mat) <- "numeric"

stopifnot(
  setequal(colnames(rna_mat), names(status))
)

rna_mat <- log2(rna_mat + 1)

rna_var <- apply(rna_mat, 1, var, na.rm = TRUE)
rna_mat <- rna_mat[
  is.finite(rna_var) &
    rna_var > 0,
  ,
  drop = FALSE
]

rna_pca <- prcomp(
  t(rna_mat),
  center = TRUE,
  scale. = FALSE
)

rna_pct <- 100 * summary(rna_pca)$importance[2, 1:2]

rna_coords <- data.table(
  sample = rownames(rna_pca$x),
  PC1 = rna_pca$x[, 1],
  PC2 = rna_pca$x[, 2]
)

rna_coords[, IKZF1_status := status[sample]]

fwrite(
  rna_coords,
  file.path(
    source_dir,
    "FigureS1H_RNA_PCA_coordinates.tsv"
  ),
  sep = "\t"
)

p_rna <- ggplot(
  rna_coords,
  aes(
    x = PC1,
    y = PC2,
    color = IKZF1_status,
    label = sample
  )
) +
  geom_point(size = 3.2) +
  geom_text_repel(
    size = 3.2,
    max.overlaps = Inf
  ) +
  scale_color_manual(
    values = status_colors,
    breaks = c("IK6", "WT")
  ) +
  labs(
    x = sprintf("PC1 (%.1f%%)", rna_pct[1]),
    y = sprintf("PC2 (%.1f%%)", rna_pct[2]),
    color = NULL,
    title = "RNA-seq"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.position = "top"
  )

atac <- fread(
  atac_file,
  skip = 1
)

count_cols <- grep(
  "\\.bam$",
  names(atac),
  value = TRUE
)

stopifnot(length(count_cols) == 18L)

atac_counts <- as.matrix(
  atac[, ..count_cols]
)

rownames(atac_counts) <- atac$Geneid
storage.mode(atac_counts) <- "integer"

sample_names <- basename(count_cols)
sample_names <- sub("\\.final\\.bam$", "", sample_names)

colnames(atac_counts) <- sample_names

cell_line <- sub("_rep[12]$", "", sample_names)
replicate <- sub("^.*_(rep[12])$", "\\1", sample_names)

cell_lines <- unique(cell_line)

atac_cell_counts <- sapply(
  cell_lines,
  function(x) {
    rowSums(
      atac_counts[
        ,
        cell_line == x,
        drop = FALSE
      ]
    )
  }
)

rownames(atac_cell_counts) <- rownames(atac_counts)
storage.mode(atac_cell_counts) <- "integer"

atac_meta <- data.frame(
  row.names = cell_lines,
  cell_line = cell_lines,
  IKZF1_status = unname(status[cell_lines])
)

stopifnot(
  !anyNA(atac_meta$IKZF1_status)
)

dds <- DESeqDataSetFromMatrix(
  countData = atac_cell_counts,
  colData = atac_meta,
  design = ~ 1
)

keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

vsd <- vst(
  dds,
  blind = TRUE
)

atac_pca <- prcomp(
  t(assay(vsd)),
  center = TRUE,
  scale. = FALSE
)

atac_pct <- 100 * summary(atac_pca)$importance[2, 1:2]

atac_coords <- data.table(
  cell_line = rownames(atac_pca$x),
  PC1 = atac_pca$x[, 1],
  PC2 = atac_pca$x[, 2]
)

atac_coords[, IKZF1_status := status[cell_line]]

fwrite(
  atac_coords,
  file.path(
    source_dir,
    "FigureS1H_ATAC_PCA_coordinates.tsv"
  ),
  sep = "\t"
)

p_atac <- ggplot(
  atac_coords,
  aes(
    x = PC1,
    y = PC2,
    color = IKZF1_status,
    label = cell_line
  )
) +
  geom_point(size = 3.2) +
  geom_text_repel(
    size = 3.0,
    max.overlaps = Inf
  ) +
  scale_color_manual(
    values = status_colors,
    breaks = c("IK6", "WT")
  ) +
  labs(
    x = sprintf("PC1 (%.1f%%)", atac_pct[1]),
    y = sprintf("PC2 (%.1f%%)", atac_pct[2]),
    color = NULL,
    title = "ATAC-seq"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.position = "top"
  )

combined <- p_rna + p_atac +
  plot_layout(guides = "collect")

ggsave(
  file.path(
    figure_dir,
    "FigureS1H_RNA_PCA.pdf"
  ),
  p_rna,
  width = 5,
  height = 4.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "FigureS1H_ATAC_PCA.pdf"
  ),
  p_atac,
  width = 5,
  height = 4.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "FigureS1H_RNA_ATAC_PCA.pdf"
  ),
  combined,
  width = 9,
  height = 4.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "FigureS1H_RNA_ATAC_PCA.png"
  ),
  combined,
  width = 9,
  height = 4.5,
  dpi = 300
)

cat("RNA genes used:", nrow(rna_mat), "\n")
cat("ATAC peaks used:", nrow(vsd), "\n")
cat("Saved Figure S1H PCA outputs\n")
