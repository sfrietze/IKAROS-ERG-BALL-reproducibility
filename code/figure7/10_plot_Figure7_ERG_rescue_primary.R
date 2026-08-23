#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
})

input_dir <- "data/figure7/D2MR73_ERG_rescue"
source_dir <- "output/figure7/source_data"
figure_dir <- "output/figure7/figures"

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
    "Figure7_ERG_rescue_primary_PCA_coordinates.tsv"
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

norm <- counts(dds, normalized = TRUE)

plot_expression <- function(gene, filename) {

  gene_id <- x[
    gene_name == gene,
    unique(gene_id)
  ]

  stopifnot(length(gene_id) == 1L)

  z <- data.table(
    sample_id = colnames(norm),
    normalized_count = as.numeric(
      norm[
        gene_id,
        colnames(norm)
      ]
    )
  )

  z <- merge(
    z,
    meta[, .(
      sample_id,
      sample_number,
      condition,
      replicate
    )],
    by = "sample_id"
  )

  z[, condition := factor(
    condition,
    levels = condition_levels
  )]

  summary <- z[
    ,
    .(
      n = .N,
      mean = mean(normalized_count),
      sem = sd(normalized_count) / sqrt(.N)
    ),
    by = condition
  ]

  fwrite(
    z,
    file.path(
      source_dir,
      paste0(
        "Figure7_ERG_rescue_",
        gene,
        "_normalized_counts.tsv"
      )
    ),
    sep = "\t"
  )

  fwrite(
    summary,
    file.path(
      source_dir,
      paste0(
        "Figure7_ERG_rescue_",
        gene,
        "_normalized_counts_summary.tsv"
      )
    ),
    sep = "\t"
  )

  p <- ggplot(
    summary,
    aes(
      condition,
      mean,
      fill = condition
    )
  ) +
    geom_col(
      width = 0.68,
      color = "black",
      linewidth = 0.45
    ) +
    geom_errorbar(
      aes(
        ymin = mean - sem,
        ymax = mean + sem
      ),
      width = 0.15,
      linewidth = 0.55
    ) +
    geom_point(
      data = z,
      aes(
        x = condition,
        y = normalized_count
      ),
      inherit.aes = FALSE,
      position = position_jitter(
        width = 0.06,
        height = 0
      ),
      size = 2.5
    ) +
    scale_fill_manual(
      values = condition_cols,
      breaks = condition_levels,
      labels = condition_labels
    ) +
    scale_x_discrete(
      labels = setNames(
        condition_labels,
        condition_levels
      )
    ) +
    labs(
      x = NULL,
      y = paste0(
        gene,
        " normalized counts"
      )
    ) +
    theme_classic(base_size = 11) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(
        angle = 35,
        hjust = 1
      )
    )

  ggsave(
    file.path(
      figure_dir,
      paste0(filename, ".pdf")
    ),
    p,
    width = 6,
    height = 4.4,
    device = cairo_pdf
  )

  ggsave(
    file.path(
      figure_dir,
      paste0(filename, ".png")
    ),
    p,
    width = 6,
    height = 4.4,
    dpi = 300
  )
}

plot_expression(
  "ERG",
  "Figure7_ERG_rescue_ERG_normalized_counts"
)

plot_expression(
  "IKZF1",
  "Figure7_ERG_rescue_IKZF1_normalized_counts"
)

contrast_summary <- fread(
  file.path(
    source_dir,
    "Figure7_ERG_rescue_DESeq2_contrast_summary.tsv"
  )
)

contrast_order <- c(
  "DOX_vs_control",
  "OHT_low_vs_control",
  "OHT_high_vs_control",
  "DOX_OHT_low_vs_DOX",
  "DOX_OHT_high_vs_DOX",
  "DOX_OHT_high_vs_low"
)

contrast_labels <- c(
  "DOX vs control",
  "4OHT low vs control",
  "4OHT high vs control",
  "DOX + 4OHT low vs DOX",
  "DOX + 4OHT high vs DOX",
  "High vs low\n(DOX + 4OHT)"
)

deg_dt <- melt(
  contrast_summary[
    ,
    .(
      contrast,
      Up = up,
      Down = down
    )
  ],
  id.vars = "contrast",
  variable.name = "direction",
  value.name = "n"
)

deg_dt[, contrast := factor(
  contrast,
  levels = contrast_order
)]

deg_dt[, direction := factor(
  direction,
  levels = c("Down", "Up")
)]

fwrite(
  deg_dt,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_DEG_counts_plot_data.tsv"
  ),
  sep = "\t"
)

p_deg <- ggplot(
  deg_dt,
  aes(
    contrast,
    n,
    fill = direction
  )
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.68,
    color = "black",
    linewidth = 0.35
  ) +
  geom_text(
    aes(label = n),
    position = position_dodge(width = 0.75),
    vjust = -0.3,
    size = 3
  ) +
  scale_fill_manual(
    values = c(
      "Down" = "#577AB2",
      "Up" = "#991B1B"
    )
  ) +
  scale_x_discrete(
    labels = setNames(
      contrast_labels,
      contrast_order
    )
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.1)
    )
  ) +
  labs(
    x = NULL,
    y = "Differentially expressed genes",
    fill = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    )
  )

make_volcano <- function(
    file_stub,
    output_stub
) {

  z <- fread(
    file.path(
      source_dir,
      paste0(
        "Figure7_ERG_rescue_DESeq2_",
        file_stub,
        ".tsv.gz"
      )
    )
  )

  z[
    ,
    category := fifelse(
      !is.na(padj) &
        padj < 0.05 &
        log2FoldChange > 1,
      "Up",
      fifelse(
        !is.na(padj) &
          padj < 0.05 &
          log2FoldChange < -1,
        "Down",
        "Not significant"
      )
    )
  ]

  n_up <- sum(z$category == "Up", na.rm = TRUE)
  n_down <- sum(z$category == "Down", na.rm = TRUE)

  z[
    ,
    category_plot := factor(
      category,
      levels = c(
        "Down",
        "Not significant",
        "Up"
      ),
      labels = c(
        sprintf("Down (n=%d)", n_down),
        "Not significant",
        sprintf("Up (n=%d)", n_up)
      )
    )
  ]

  z[
    ,
    neg_log10_padj := -log10(
      pmax(
        padj,
        .Machine$double.xmin
      )
    )
  ]

  top_up <- z[
    category == "Up"
  ][
    order(padj)
  ][
    1:min(.N, 5),
    gene_name
  ]

  top_down <- z[
    category == "Down"
  ][
    order(padj)
  ][
    1:min(.N, 5),
    gene_name
  ]

  label_genes <- unique(
    c(
      "ERG",
      "IKZF1",
      top_up,
      top_down
    )
  )

  z[
    ,
    label := fifelse(
      gene_name %in% label_genes,
      gene_name,
      NA_character_
    )
  ]

  fwrite(
    z[
      ,
      .(
        gene_id,
        gene_name,
        gene_biotype,
        baseMean,
        log2FoldChange,
        pvalue,
        padj,
        category
      )
    ],
    file.path(
      source_dir,
      paste0(
        output_stub,
        "_source_data.tsv.gz"
      )
    ),
    sep = "\t"
  )

  cols <- setNames(
    c(
      "#577AB2",
      "grey75",
      "#991B1B"
    ),
    c(
      sprintf("Down (n=%d)", n_down),
      "Not significant",
      sprintf("Up (n=%d)", n_up)
    )
  )

  p <- ggplot(
    z,
    aes(
      log2FoldChange,
      neg_log10_padj
    )
  ) +
    geom_point(
      aes(color = category_plot),
      size = 1.4
    ) +
    geom_vline(
      xintercept = c(-1, 1),
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_text_repel(
      aes(label = label),
      size = 3,
      max.overlaps = Inf,
      na.rm = TRUE
    ) +
    scale_color_manual(values = cols) +
    labs(
      x = expression(log[2] * " fold change"),
      y = expression(-log[10] * " adjusted P value"),
      color = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      legend.position = "top"
    )

  ggsave(
    file.path(
      figure_dir,
      paste0(output_stub, ".pdf")
    ),
    p,
    width = 5.3,
    height = 4.8,
    device = cairo_pdf
  )

  ggsave(
    file.path(
      figure_dir,
      paste0(output_stub, ".png")
    ),
    p,
    width = 5.3,
    height = 4.8,
    dpi = 300
  )
}

make_volcano(
  "DOX_vs_control",
  "Figure7_ERG_rescue_volcano_DOX_vs_control"
)

make_volcano(
  "DOX_OHT_low_vs_DOX",
  "Figure7_ERG_rescue_volcano_DOX_OHT_low_vs_DOX"
)

make_volcano(
  "DOX_OHT_high_vs_DOX",
  "Figure7_ERG_rescue_volcano_DOX_OHT_high_vs_DOX"
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_rescue_PCA.pdf"
  ),
  p_pca,
  width = 6.5,
  height = 5.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_rescue_PCA.png"
  ),
  p_pca,
  width = 6.5,
  height = 5.2,
  dpi = 300
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_rescue_DEG_counts.pdf"
  ),
  p_deg,
  width = 8,
  height = 4.8,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_rescue_DEG_counts.png"
  ),
  p_deg,
  width = 8,
  height = 4.8,
  dpi = 300
)

cat("\nSaved:\n")
cat("Figure7_ERG_rescue_PCA\n")
cat("Figure7_ERG_rescue_ERG_normalized_counts\n")
cat("Figure7_ERG_rescue_IKZF1_normalized_counts\n")
cat("Figure7_ERG_rescue_DEG_counts\n")
cat("Figure7_ERG_rescue_volcano_DOX_vs_control\n")
cat("Figure7_ERG_rescue_volcano_DOX_OHT_low_vs_DOX\n")
cat("Figure7_ERG_rescue_volcano_DOX_OHT_high_vs_DOX\n")
