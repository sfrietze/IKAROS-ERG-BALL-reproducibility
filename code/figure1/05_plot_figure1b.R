#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

outdir <- "output/figure1"
figure_dir <- file.path(outdir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

rna_vst_file <- "data/rna/vst_expression.tsv.gz"
rna_meta_file <- "data/rna/sample_metadata.tsv"
rna_res_file <- "data/rna/deseq2_results.tsv.gz"

atac_vst_file <- "data/atac/vst_accessibility.tsv.gz"
atac_res_file <- "data/atac/deseq2_results.tsv.gz"

condition_colors <- c(
  CON = "#82D0E8",
  IK1 = "#4C78A8"
)

cell_shapes <- c(
  MXP5 = 16,
  PDX2 = 17
)

rna_status_colors <- c(
  Down = "#4C78A8",
  NS = "grey82",
  Up = "#E45756"
)

atac_status_colors <- c(
  Closed = "#4C78A8",
  NS = "grey82",
  Open = "#E45756"
)

panel_theme <- theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.7
    ),
    axis.line = element_blank(),
    axis.text = element_text(
      color = "black",
      size = 9
    ),
    axis.title = element_text(
      color = "black",
      size = 10
    ),
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.5
    ),
    plot.title = element_text(
      size = 11,
      face = "bold",
      hjust = 0.5
    ),
    legend.title = element_blank(),
    legend.text = element_text(size = 9),
    legend.key.height = grid::unit(0.16, "in"),
    legend.key.width = grid::unit(0.16, "in"),
    plot.margin = margin(7, 7, 7, 7),
    aspect.ratio = 1
  )

read_expression_matrix <- function(path, feature_candidates) {
  x <- fread(path, check.names = FALSE)

  feature_col <- intersect(
    feature_candidates,
    names(x)
  )[1]

  if (is.na(feature_col)) {
    feature_col <- names(x)[1]
  }

  annotation_cols <- intersect(
    c(
      feature_col,
      "chr",
      "chrom",
      "chromosome",
      "start",
      "end",
      "status",
      "baseMean",
      "log2FoldChange",
      "lfcSE",
      "stat",
      "pvalue",
      "padj",
      "regulation"
    ),
    names(x)
  )

  sample_cols <- setdiff(
    names(x),
    annotation_cols
  )

  if (length(sample_cols) < 2) {
    stop(
      "Could not identify sample columns in ",
      path,
      ". Available columns: ",
      paste(names(x), collapse = ", ")
    )
  }

  numeric_data <- x[, ..sample_cols]

  numeric_data[] <- lapply(
    numeric_data,
    function(z) suppressWarnings(as.numeric(z))
  )

  keep_cols <- vapply(
    numeric_data,
    function(z) any(is.finite(z)),
    logical(1)
  )

  numeric_data <- numeric_data[, keep_cols, with = FALSE]
  sample_cols <- names(numeric_data)

  mat <- as.matrix(numeric_data)
  storage.mode(mat) <- "double"

  rownames(mat) <- make.unique(
    as.character(x[[feature_col]])
  )

  if (anyNA(mat)) {
    bad_rows <- rowSums(!is.finite(mat)) > 0
    mat <- mat[!bad_rows, , drop = FALSE]
  }

  list(
    matrix = mat,
    feature_col = feature_col,
    sample_cols = sample_cols
  )
}

run_pca <- function(mat, metadata) {
  common <- intersect(
    metadata$sample,
    colnames(mat)
  )

  if (length(common) < 2) {
    stop(
      "Fewer than two metadata samples matched matrix columns.\n",
      "Metadata samples: ",
      paste(metadata$sample, collapse = ", "),
      "\nMatrix columns: ",
      paste(colnames(mat), collapse = ", ")
    )
  }

  metadata <- metadata[
    match(common, metadata$sample),
  ]

  mat <- mat[, common, drop = FALSE]

  keep_rows <- apply(
    mat,
    1,
    function(z) {
      all(is.finite(z)) &&
        stats::var(z) > 0
    }
  )

  mat <- mat[keep_rows, , drop = FALSE]

  pca <- prcomp(
    t(mat),
    center = TRUE,
    scale. = FALSE
  )

  percent <- 100 * (
    pca$sdev^2 /
      sum(pca$sdev^2)
  )

  coords <- data.table(
    sample = rownames(pca$x),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2]
  )

  coords <- merge(
    coords,
    as.data.table(metadata),
    by = "sample",
    all.x = TRUE,
    sort = FALSE
  )

  coords[, sample := factor(
    sample,
    levels = common
  )]

  setorder(coords, sample)
  coords[, sample := as.character(sample)]

  list(
    coordinates = coords,
    percent = percent
  )
}

make_pca_plot <- function(pca_result, title) {
  ggplot(
    pca_result$coordinates,
    aes(
      x = PC1,
      y = PC2,
      color = condition,
      shape = cell_line
    )
  ) +
    geom_point(
      size = 3.4,
      stroke = 0.8,
      alpha = 1
    ) +
    scale_color_manual(
      values = condition_colors,
      breaks = c("CON", "IK1")
    ) +
    scale_shape_manual(
      values = cell_shapes,
      breaks = c("MXP5", "PDX2")
    ) +
    labs(
      x = sprintf(
        "PC1 (%.1f%%)",
        pca_result$percent[1]
      ),
      y = sprintf(
        "PC2 (%.1f%%)",
        pca_result$percent[2]
      ),
      title = title
    ) +
    guides(
      color = guide_legend(
        order = 1,
        override.aes = list(
          shape = 16,
          size = 3
        )
      ),
      shape = guide_legend(
        order = 2,
        override.aes = list(
          color = "black",
          size = 3
        )
      )
    ) +
    panel_theme
}

save_square_plot <- function(plot, filename) {
  ggsave(
    file.path(figure_dir, filename),
    plot,
    width = 4.25,
    height = 4.25,
    units = "in",
    device = cairo_pdf
  )
}

rna_meta <- fread(rna_meta_file)

required_meta <- c(
  "sample",
  "condition",
  "cell_line"
)

missing_meta <- setdiff(
  required_meta,
  names(rna_meta)
)

if (length(missing_meta)) {
  stop(
    "RNA metadata is missing: ",
    paste(missing_meta, collapse = ", ")
  )
}

rna_meta[, condition := fifelse(
  condition %in% c("IK", "IK1"),
  "IK1",
  "CON"
)]

rna_meta[, condition := factor(
  condition,
  levels = c("CON", "IK1")
)]

rna_meta[, cell_line := factor(
  cell_line,
  levels = c("MXP5", "PDX2")
)]

rna_vst <- read_expression_matrix(
  rna_vst_file,
  c(
    "Gene",
    "GeneID",
    "gene",
    "gene_symbol",
    "GeneSymbol",
    "symbol",
    "SYMBOL"
  )
)

rna_pca <- run_pca(
  rna_vst$matrix,
  as.data.frame(rna_meta)
)

fwrite(
  rna_pca$coordinates,
  file.path(
    outdir,
    "RNA_PCA_coordinates.tsv"
  ),
  sep = "\t"
)

p_rna_pca <- make_pca_plot(
  rna_pca,
  "RNA-seq"
)

rna_res <- fread(
  rna_res_file,
  check.names = FALSE
)

gene_col <- intersect(
  c(
    "Gene",
    "gene",
    "gene_symbol",
    "GeneSymbol",
    "symbol",
    "SYMBOL"
  ),
  names(rna_res)
)[1]

if (is.na(gene_col)) {
  stop(
    "No gene identifier column found in ",
    rna_res_file
  )
}

rna_res[, log2FoldChange := as.numeric(log2FoldChange)]
rna_res[, padj := as.numeric(padj)]

rna_res[, status := fifelse(
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange > 1,
  "Up",
  fifelse(
    !is.na(padj) &
      padj < 0.05 &
      log2FoldChange < -1,
    "Down",
    "NS"
  )
)]

rna_res[, minus_log10_padj := -log10(
  pmax(padj, .Machine$double.xmin)
)]

rna_res[
  !is.finite(minus_log10_padj),
  minus_log10_padj := NA_real_
]

rna_labels <- rbind(
  rna_res[
    status == "Up" &
      !grepl("^ENSG", get(gene_col))
  ][
    order(padj, -abs(log2FoldChange))
  ][
    1:min(.N, 6)
  ],
  rna_res[
    status == "Down" &
      !grepl("^ENSG", get(gene_col))
  ][
    order(padj, -abs(log2FoldChange))
  ][
    1:min(.N, 6)
  ],
  fill = TRUE
)

ikzf1_label <- rna_res[
  toupper(trimws(as.character(get(gene_col)))) == "IKZF1"
][
  order(padj)
][
  1
]

if (nrow(ikzf1_label) != 1) {
  stop("IKZF1 was not uniquely identified in the RNA-seq results.")
}

rna_labels <- rna_labels[
  toupper(trimws(as.character(get(gene_col)))) != "IKZF1"
]

p_rna_volcano <- ggplot(
  rna_res,
  aes(
    x = log2FoldChange,
    y = minus_log10_padj
  )
) +
  geom_point(
    aes(color = status),
    size = 1.6,
    alpha = 1,
    na.rm = TRUE
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey40"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey40"
  ) +
  geom_text_repel(
    data = ikzf1_label,
    aes(label = .data[[gene_col]]),
    size = 3,
    fontface = "italic",
    box.padding = 0.3,
    point.padding = 0.15,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 1,
    show.legend = FALSE
  ) +
  geom_text_repel(
    data = rna_labels,
    aes(
      label = .data[[gene_col]]
    ),
    size = 3,
    box.padding = 0.3,
    point.padding = 0.15,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 1,
    show.legend = FALSE
  ) +
  annotate(
    "label",
    x = Inf,
    y = Inf,
    label = sprintf(
      "%d up\n%d down",
      rna_res[status == "Up", .N],
      rna_res[status == "Down", .N]
    ),
    hjust = 1.05,
    vjust = 1.08,
    size = 3.4,
    lineheight = 0.9,
    label.size = 0.5,
    fill = "white"
  ) +
  scale_color_manual(
    values = rna_status_colors,
    breaks = c("Down", "NS", "Up")
  ) +
  labs(
    x = expression(log[2]~fold~change),
    y = expression(-log[10]~adjusted~italic(P)),
    title = "RNA-seq"
  ) +
  panel_theme

atac_vst <- read_expression_matrix(
  atac_vst_file,
  c(
    "PeakID",
    "peak_id",
    "peak",
    "Peak",
    "region",
    "feature",
    "ID",
    "Row.names"
  )
)

atac_samples <- colnames(
  atac_vst$matrix
)

atac_meta <- data.frame(
  sample = atac_samples,
  condition = ifelse(
    grepl(
      "IK",
      atac_samples,
      ignore.case = TRUE
    ),
    "IK1",
    "CON"
  ),
  cell_line = ifelse(
    grepl(
      "MXP5|^M",
      basename(atac_samples),
      ignore.case = TRUE
    ),
    "MXP5",
    "PDX2"
  ),
  stringsAsFactors = FALSE
)

atac_meta$condition <- factor(
  atac_meta$condition,
  levels = c("CON", "IK1")
)

atac_meta$cell_line <- factor(
  atac_meta$cell_line,
  levels = c("MXP5", "PDX2")
)

atac_pca <- run_pca(
  atac_vst$matrix,
  atac_meta
)

fwrite(
  atac_pca$coordinates,
  file.path(
    outdir,
    "ATAC_PCA_coordinates.tsv"
  ),
  sep = "\t"
)

p_atac_pca <- make_pca_plot(
  atac_pca,
  "ATAC-seq"
)

atac_res <- fread(
  atac_res_file,
  check.names = FALSE
)

atac_res[, log2FoldChange := as.numeric(log2FoldChange)]
atac_res[, padj := as.numeric(padj)]

atac_res[, status := fifelse(
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange > 1,
  "Open",
  fifelse(
    !is.na(padj) &
      padj < 0.05 &
      log2FoldChange < -1,
    "Closed",
    "NS"
  )
)]

atac_res[, minus_log10_padj := -log10(
  pmax(padj, .Machine$double.xmin)
)]

atac_res[
  !is.finite(minus_log10_padj),
  minus_log10_padj := NA_real_
]

p_atac_volcano <- ggplot(
  atac_res,
  aes(
    x = log2FoldChange,
    y = minus_log10_padj
  )
) +
  geom_point(
    aes(color = status),
    size = 1.6,
    alpha = 1,
    na.rm = TRUE
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey40"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey40"
  ) +
  annotate(
    "label",
    x = Inf,
    y = Inf,
    label = sprintf(
      "%d open\n%d closed",
      atac_res[status == "Open", .N],
      atac_res[status == "Closed", .N]
    ),
    hjust = 1.05,
    vjust = 1.08,
    size = 3.4,
    lineheight = 0.9,
    label.size = 0.5,
    fill = "white"
  ) +
  scale_color_manual(
    values = atac_status_colors,
    breaks = c("Closed", "NS", "Open")
  ) +
  labs(
    x = expression(log[2]~fold~change),
    y = expression(-log[10]~adjusted~italic(P)),
    title = "ATAC-seq"
  ) +
  panel_theme

save_square_plot(
  p_rna_pca,
  "Figure1B_RNA_PCA.pdf"
)

save_square_plot(
  p_rna_volcano,
  "Figure1B_RNA_volcano.pdf"
)

save_square_plot(
  p_atac_pca,
  "Figure1B_ATAC_PCA.pdf"
)

save_square_plot(
  p_atac_volcano,
  "Figure1B_ATAC_volcano.pdf"
)

combined <- (
  p_rna_pca |
    p_rna_volcano
) / (
  p_atac_pca |
    p_atac_volcano
) +
  plot_layout(
    widths = c(1, 1),
    heights = c(1, 1)
  )

ggsave(
  file.path(
    figure_dir,
    "Figure1B_RNA_ATAC_2x2.pdf"
  ),
  combined,
  width = 8.5,
  height = 8.5,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure1B_RNA_ATAC_2x2.png"
  ),
  combined,
  width = 8.5,
  height = 8.5,
  units = "in",
  dpi = 600
)

cat("RNA PCA samples:", nrow(rna_pca$coordinates), "\n")
cat("RNA DEGs:", rna_res[status != "NS", .N], "\n")
cat("  Up:", rna_res[status == "Up", .N], "\n")
cat("  Down:", rna_res[status == "Down", .N], "\n")

cat("ATAC PCA samples:", nrow(atac_pca$coordinates), "\n")
cat("ATAC DARs:", atac_res[status != "NS", .N], "\n")
cat("  Open:", atac_res[status == "Open", .N], "\n")
cat("  Closed:", atac_res[status == "Closed", .N], "\n")
