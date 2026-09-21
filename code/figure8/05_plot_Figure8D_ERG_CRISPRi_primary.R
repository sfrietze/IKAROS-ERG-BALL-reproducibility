#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

input_dir <- "data/figure8/M72NNN_ERG_CRISPRi"
figure_dir <- "output/figure8/figures"
source_dir <- "output/figure8/source_data"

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

de_file <- file.path(
  source_dir,
  "Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
)

gsea_file <- file.path(
  source_dir,
  "Figure7_ERG_CRISPRi_GSEA_primary.tsv.gz"
)

x <- fread(expr_file)
meta <- fread(metadata_file)
de <- fread(de_file)
gsea <- fread(gsea_file)

primary <- copy(
  meta[
    primary_analysis == "yes"
  ]
)

stopifnot(
  nrow(primary) == 8L,
  all(primary$cell_line == "PDX2")
)

setorder(
  primary,
  sample_number
)


count_cols <- paste0(
  primary$sample_id,
  "_count"
)

stopifnot(
  all(count_cols %in% names(x))
)

count_mat <- as.matrix(
  x[, ..count_cols]
)

rownames(count_mat) <- x$gene_id
colnames(count_mat) <- primary$sample_id

count_mat <- round(count_mat)
storage.mode(count_mat) <- "integer"

keep <- rowSums(
  count_mat >= 10
) >= 2

count_mat <- count_mat[
  keep,
  ,
  drop = FALSE
]

coldata <- data.frame(
  row.names = primary$sample_id,
  replicate = factor(
    primary$replicate
  ),
  condition = factor(
    primary$condition,
    levels = c(
      "control",
      "ERG_CRISPRi"
    )
  )
)

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = coldata,
  design = ~ replicate + condition
)

dds <- DESeq(
  dds,
  quiet = TRUE
)


vsd <- vst(
  dds,
  blind = FALSE
)

pca <- prcomp(
  t(assay(vsd)),
  center = TRUE,
  scale. = FALSE
)

variance <- 100 *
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
  primary[
    ,
    .(
      sample_id,
      sample_number,
      original_name,
      condition,
      guide,
      replicate
    )
  ],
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
    "Figure8D_primary_PCA_coordinates.tsv"
  ),
  sep = "\t"
)

p_pca <- ggplot(
  pca_dt,
  aes(
    x = PC1,
    y = PC2,
    color = condition,
    shape = factor(replicate),
    label = guide
  )
) +
  geom_point(
    size = 4
  ) +
  geom_text_repel(
    size = 3.4,
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.2
  ) +
  scale_color_manual(
    values = c(
      "control" = "#4D4D4D",
      "ERG_CRISPRi" = "#991B1B"
    ),
    labels = c(
      "control" = "NT control",
      "ERG_CRISPRi" = "ERG gRNA"
    )
  ) +
  labs(
    x = sprintf(
      "PC1 (%.1f%%)",
      variance[1]
    ),
    y = sprintf(
      "PC2 (%.1f%%)",
      variance[2]
    ),
    color = NULL,
    shape = "Replicate"
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    legend.position = "right"
  )


volcano <- copy(de)

volcano[
  ,
  category := "Not significant"
]

volcano[
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange > 1,
  category := "Up"
]

volcano[
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange < -1,
  category := "Down"
]

volcano[
  ,
  neg_log10_padj := -log10(
    pmax(
      padj,
      .Machine$double.xmin
    )
  )
]

## Label ERG plus strongest DE genes.
top_up <- volcano[
  category == "Up"
][
  order(padj)
][
  1:min(.N, 6),
  gene_name
]

top_down <- volcano[
  category == "Down"
][
  order(padj)
][
  1:min(.N, 6),
  gene_name
]

label_genes <- unique(
  c(
    "ERG",
    top_up,
    top_down
  )
)

volcano[
  ,
  label := fifelse(
    gene_name %in% label_genes,
    gene_name,
    NA_character_
  )
]

volcano_source <- volcano[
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
]

fwrite(
  volcano_source,
  file.path(
    source_dir,
    "Figure8D_ERG_CRISPRi_volcano_source_data.tsv.gz"
  ),
  sep = "\t"
)

n_up <- sum(volcano$category == "Up", na.rm = TRUE)
n_down <- sum(volcano$category == "Down", na.rm = TRUE)

volcano[, category_plot := factor(
  category,
  levels = c("Down", "Not significant", "Up"),
  labels = c(
    sprintf("Down (n=%d)", n_down),
    "Not significant",
    sprintf("Up (n=%d)", n_up)
  )
)]

p_volcano <- ggplot(
  volcano,
  aes(
    x = log2FoldChange,
    y = neg_log10_padj
  )
) +
  geom_point(
    aes(color = category_plot),
    size = 1.5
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
    size = 3.2,
    na.rm = TRUE,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25
  ) +
  scale_color_manual(
    values = setNames(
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
  ) +
  labs(
    x = expression(log[2] * " fold change"),
    y = expression(-log[10] * " adjusted P value"),
    color = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    legend.justification = "center"
  )


deg_counts <- data.table(
  direction = c(
    "Down",
    "Up"
  ),
  n = c(
    sum(
      volcano$category == "Down",
      na.rm = TRUE
    ),
    sum(
      volcano$category == "Up",
      na.rm = TRUE
    )
  )
)

deg_counts[
  ,
  direction := factor(
    direction,
    levels = c(
      "Down",
      "Up"
    )
  )
]

fwrite(
  deg_counts,
  file.path(
    source_dir,
    "Figure8D_primary_DEG_counts.tsv"
  ),
  sep = "\t"
)

p_deg <- ggplot(
  deg_counts,
  aes(
    x = direction,
    y = n,
    fill = direction
  )
) +
  geom_col(
    width = 0.65,
    color = "black",
    linewidth = 0.4
  ) +
  geom_text(
    aes(
      label = n
    ),
    vjust = -0.4,
    size = 4
  ) +
  scale_fill_manual(
    values = c(
      "Down" = "#577AB2",
      "Up" = "#991B1B"
    )
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0,
        0.12
      )
    )
  ) +
  labs(
    x = NULL,
    y = "Differentially expressed genes"
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    legend.position = "none"
  )


erg_id <- x[
  gene_name == "ERG",
  unique(gene_id)
]

stopifnot(
  length(erg_id) == 1L,
  erg_id %in% rownames(dds)
)

norm <- counts(
  dds,
  normalized = TRUE
)

erg_dt <- data.table(
  sample_id = colnames(norm),
  normalized_count = as.numeric(
    norm[
      erg_id,
      colnames(norm)
    ]
  )
)

erg_dt <- merge(
  erg_dt,
  primary[
    ,
    .(
      sample_id,
      sample_number,
      guide,
      condition,
      replicate
    )
  ],
  by = "sample_id",
  all.x = TRUE
)

erg_dt[
  ,
  guide := factor(
    guide,
    levels = c(
      "NT1",
      "NT2",
      "ERG_g1",
      "ERG_g2"
    )
  )
]

setorder(
  erg_dt,
  replicate,
  guide
)

fwrite(
  erg_dt,
  file.path(
    source_dir,
    "Figure8D_primary_ERG_normalized_counts.tsv"
  ),
  sep = "\t"
)

erg_dt[, group := fifelse(
  guide %in% c("NT1", "NT2"),
  "NT",
  "ERG gRNA"
)]

erg_dt[, group := factor(
  group,
  levels = c("NT", "ERG gRNA")
)]

erg_summary <- erg_dt[
  ,
  .(
    n = .N,
    mean_normalized_count = mean(normalized_count),
    sem = sd(normalized_count) / sqrt(.N)
  ),
  by = group
]

fwrite(
  erg_summary,
  file.path(
    source_dir,
    "Figure8D_primary_ERG_normalized_counts_summary.tsv"
  ),
  sep = "\t"
)

p_erg <- ggplot(
  erg_summary,
  aes(
    x = group,
    y = mean_normalized_count,
    fill = group
  )
) +
  geom_col(
    width = 0.65,
    color = "black",
    linewidth = 0.5
  ) +
  geom_errorbar(
    aes(
      ymin = mean_normalized_count - sem,
      ymax = mean_normalized_count + sem
    ),
    width = 0.15,
    linewidth = 0.6
  ) +
  geom_point(
    data = erg_dt,
    aes(
      x = group,
      y = normalized_count
    ),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0.07,
      height = 0
    ),
    size = 2.5
  ) +
  scale_fill_manual(
    values = c(
      "NT" = "grey70",
      "ERG gRNA" = "#991B1B"
    )
  ) +
  labs(
    x = NULL,
    y = "ERG normalized counts"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none"
  )



itga6_id <- x[
  gene_name == "ITGA6",
  unique(gene_id)
]

stopifnot(
  length(itga6_id) == 1L,
  itga6_id %in% rownames(dds)
)

itga6_dt <- data.table(
  sample_id = colnames(norm),
  normalized_count = as.numeric(
    norm[
      itga6_id,
      colnames(norm)
    ]
  )
)

itga6_dt <- merge(
  itga6_dt,
  primary[
    ,
    .(
      sample_id,
      sample_number,
      guide,
      condition,
      replicate
    )
  ],
  by = "sample_id",
  all.x = TRUE
)

itga6_dt[
  ,
  group := fifelse(
    guide %in% c("NT1", "NT2"),
    "NT",
    "ERG gRNA"
  )
]

itga6_dt[
  ,
  group := factor(
    group,
    levels = c(
      "NT",
      "ERG gRNA"
    )
  )
]

itga6_summary <- itga6_dt[
  ,
  .(
    n = .N,
    mean_normalized_count = mean(normalized_count),
    sem = sd(normalized_count) / sqrt(.N)
  ),
  by = group
]

fwrite(
  itga6_dt,
  file.path(
    source_dir,
    "Figure8D_primary_ITGA6_normalized_counts.tsv"
  ),
  sep = "\t"
)

fwrite(
  itga6_summary,
  file.path(
    source_dir,
    "Figure8D_primary_ITGA6_normalized_counts_summary.tsv"
  ),
  sep = "\t"
)

p_itga6 <- ggplot(
  itga6_summary,
  aes(
    x = group,
    y = mean_normalized_count,
    fill = group
  )
) +
  geom_col(
    width = 0.65,
    color = "black",
    linewidth = 0.5
  ) +
  geom_errorbar(
    aes(
      ymin = mean_normalized_count - sem,
      ymax = mean_normalized_count + sem
    ),
    width = 0.15,
    linewidth = 0.6
  ) +
  geom_point(
    data = itga6_dt,
    aes(
      x = group,
      y = normalized_count
    ),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0.07,
      height = 0
    ),
    size = 2.5
  ) +
  scale_fill_manual(
    values = c(
      "NT" = "grey70",
      "ERG gRNA" = "#991B1B"
    )
  ) +
  labs(
    x = NULL,
    y = "ITGA6 normalized counts"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none"
  )

gsea_plot <- copy(
  gsea[
    !is.na(padj) &
      padj < 0.05
  ]
)

gsea_plot[, abs_NES := abs(NES)]

gsea_up <- gsea_plot[
  NES > 0
][
  order(padj, -abs_NES)
][
  1:min(.N, 6)
]

gsea_down <- gsea_plot[
  NES < 0
][
  order(padj, -abs_NES)
][
  1:min(.N, 6)
]

gsea_show <- rbind(
  gsea_up,
  gsea_down,
  fill = TRUE
)

clean_pathway <- function(x) {
  x <- sub(
    "^(HALLMARK|REACTOME|KEGG|WP|SIG)_",
    "",
    x
  )
  x <- gsub("_", " ", x)
  x <- tools::toTitleCase(tolower(x))

  x <- gsub(
    "Antigen Activates B Cell Receptor Bcr Leading To Generation Of Second Messengers",
    "BCR Activation / Second Messengers",
    x,
    fixed = TRUE
  )

  x <- gsub(
    "Srp Dependent Cotranslational Protein Targeting To Membrane",
    "Cotranslational Protein Targeting",
    x,
    fixed = TRUE
  )

  x <- gsub(
    "Response Of Eif2ak4 Gcn2 To Amino Acid Deficiency",
    "GCN2 Response To Amino Acid Deficiency",
    x,
    fixed = TRUE
  )

  x
}

gsea_show[, pathway_label := clean_pathway(pathway)]

gsea_show[, direction := fifelse(
  NES > 0,
  "Up in ERG CRISPRi",
  "Down in ERG CRISPRi"
)]

gsea_show[, pathway_label := factor(
  pathway_label,
  levels = pathway_label[order(NES)]
)]

fwrite(
  gsea_show[
    ,
    .(
      pathway,
      pathway_label,
      NES,
      pval,
      padj,
      size,
      direction
    )
  ],
  file.path(
    source_dir,
    "Figure8D_primary_GSEA_plot_source_data.tsv"
  ),
  sep = "\t"
)

p_gsea <- ggplot(
  gsea_show,
  aes(
    x = NES,
    y = pathway_label,
    fill = direction
  )
) +
  geom_col(
    width = 0.72
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.5
  ) +
  scale_fill_manual(
    values = c(
      "Down in ERG CRISPRi" = "#577AB2",
      "Up in ERG CRISPRi" = "#991B1B"
    )
  ) +
  labs(
    x = "Normalized enrichment score (NES)",
    y = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "top",
    axis.text.y = element_text(size = 8.5)
  )


save_panel <- function(
    plot,
    filename,
    width,
    height
) {

  ggsave(
    file.path(
      figure_dir,
      paste0(
        filename,
        ".pdf"
      )
    ),
    plot,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf,
    bg = "white"
  )

  ggsave(
    file.path(
      figure_dir,
      paste0(
        filename,
        ".png"
      )
    ),
    plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )
}

save_panel(
  p_pca,
  "Figure8D_primary_PCA",
  5.2,
  4.5
)

save_panel(
  p_volcano,
  "Figure8D_ERG_CRISPRi_volcano",
  5.2,
  4.6
)

save_panel(
  p_deg,
  "Figure8D_primary_DEG_counts",
  3.7,
  4.2
)

save_panel(
  p_erg,
  "Figure8D_primary_ERG_normalized_counts",
  4.5,
  4.2
)


save_panel(
  p_itga6,
  "Figure8D_primary_ITGA6_normalized_counts",
  4.5,
  4.2
)

save_panel(
  p_gsea,
  "Figure8D_primary_GSEA",
  7.3,
  5.2
)


top_row <- p_pca + p_volcano

middle_row <- p_deg + p_erg

combined <- (
  top_row /
  middle_row /
  p_gsea
) +
  plot_layout(
    heights = c(
      1,
      0.9,
      1.2
    )
  )

ggsave(
  file.path(
    figure_dir,
    "Figure8D_ERG_CRISPRi_primary_summary.pdf"
  ),
  combined,
  width = 10.5,
  height = 13,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  file.path(
    figure_dir,
    "Figure8D_ERG_CRISPRi_primary_summary.png"
  ),
  combined,
  width = 10.5,
  height = 13,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("\n===== PRIMARY FIGURE 7 SUMMARY =====\n")

cat(
  "Primary samples:",
  nrow(primary),
  "\n"
)

cat(
  "Upregulated DEGs:",
  deg_counts[
    direction == "Up",
    n
  ],
  "\n"
)

cat(
  "Downregulated DEGs:",
  deg_counts[
    direction == "Down",
    n
  ],
  "\n"
)

cat("\nERG normalized counts:\n")
print(
  erg_dt[
    ,
    .(
      sample_id,
      guide,
      replicate,
      normalized_count
    )
  ]
)

cat("\nGSEA pathways plotted:\n")
print(
  gsea_show[
    ,
    .(
      pathway,
      NES,
      padj
    )
  ]
)

cat("\nSaved primary Figure 7 panels.\n")
