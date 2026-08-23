#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

class_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

counts_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_normalized_counts.tsv.gz"
)

qc_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_sample_QC.tsv"
)

outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

dclass <- fread(class_file)
counts <- fread(counts_file, check.names = FALSE)
qc <- fread(qc_file)

genes <- dclass[
  IK1_ERG_class %in% c(
    "Concordant down",
    "Concordant up"
  )
]

stopifnot(nrow(genes) == 120)

genes[
  ,
  rescue_block := fcase(
    IK1_ERG_class == "Concordant down" &
      rescue_high_expected == TRUE,
    "Shared down - rescued",

    IK1_ERG_class == "Concordant down" &
      rescue_high_expected == FALSE,
    "Shared down - not rescued",

    IK1_ERG_class == "Concordant up" &
      rescue_high_expected == TRUE,
    "Shared up - rescued",

    IK1_ERG_class == "Concordant up" &
      rescue_high_expected == FALSE,
    "Shared up - not rescued"
  )
]

block_levels <- c(
  "Shared down - rescued",
  "Shared down - not rescued",
  "Shared up - rescued",
  "Shared up - not rescued"
)

block_labels <- c(
  "Shared down - rescued" =
    "Shared down, rescued (n=23)",
  "Shared down - not rescued" =
    "Shared down, not rescued (n=62)",
  "Shared up - rescued" =
    "Shared up, rescued (n=15)",
  "Shared up - not rescued" =
    "Shared up, not rescued (n=20)"
)

cat("\n===== 120-GENE BLOCK COUNTS =====\n")
print(
  genes[
    ,
    .N,
    by = rescue_block
  ][order(match(rescue_block, block_levels))]
)

sample_cols <- setdiff(
  names(counts),
  c("gene_id", "gene_name", "gene_biotype")
)

setorder(qc, sample_number)

stopifnot(length(sample_cols) == nrow(qc))

sample_map <- data.table(
  count_column = sample_cols,
  sample_id = qc$sample_id,
  sample_number = qc$sample_number,
  replicate = qc$replicate,
  condition = qc$condition
)

x <- counts[
  gene_name %in% genes$gene_name
]

if (uniqueN(x$gene_name) != 120) {
  missing <- setdiff(
    genes$gene_name,
    unique(x$gene_name)
  )

  stop(
    "Missing concordant genes from normalized counts: ",
    paste(missing, collapse = ", ")
  )
}

long <- melt(
  x,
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
  genes[
    ,
    .(
      gene_name,
      IK1_log2FC,
      IK1_padj,
      ERG_log2FC,
      ERG_padj,
      rescue_low_log2FC,
      rescue_low_padj,
      rescue_high_log2FC,
      rescue_high_padj,
      IK1_ERG_class,
      rescue_high_expected,
      rescue_block
    )
  ],
  by = "gene_name",
  all.x = TRUE,
  sort = FALSE
)

plot_dt[
  ,
  block_label := block_labels[rescue_block]
]

plot_dt[
  ,
  block_label := factor(
    block_label,
    levels = unname(block_labels[block_levels])
  )
]

gene_order <- rbindlist(
  lapply(
    block_levels,
    function(bl) {

      g <- genes[
        rescue_block == bl
      ]

      if (grepl("down", bl, ignore.case = TRUE)) {
        if (grepl("rescued$", bl)) {
          setorder(
            g,
            -rescue_high_log2FC,
            ERG_padj
          )
        } else {
          setorder(
            g,
            ERG_log2FC,
            ERG_padj
          )
        }
      } else {
        if (grepl("rescued$", bl)) {
          setorder(
            g,
            rescue_high_log2FC,
            ERG_padj
          )
        } else {
          setorder(
            g,
            -ERG_log2FC,
            ERG_padj
          )
        }
      }

      g[
        ,
        .(
          gene_name,
          rescue_block
        )
      ]
    }
  )
)

plot_dt[
  ,
  gene_name := factor(
    gene_name,
    levels = rev(gene_order$gene_name)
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
    "Figure7_IK1_ERG_120_concordant_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  plot_dt,
  file.path(
    srcdir,
    "Figure7_IK1_ERG_120_concordant_rescue_heatmap.tsv"
  ),
  sep = "\t"
)

## Defining perturbation effect-size heatmap

lfc_dt <- genes[
  ,
  .(
    gene_name,
    rescue_block,
    `IK1` = IK1_log2FC,
    `ERG CRISPRi` = ERG_log2FC
  )
]

lfc_dt <- melt(
  lfc_dt,
  id.vars = c(
    "gene_name",
    "rescue_block"
  ),
  variable.name = "perturbation",
  value.name = "log2FC"
)

lfc_dt[
  ,
  block_label := block_labels[rescue_block]
]

lfc_dt[
  ,
  block_label := factor(
    block_label,
    levels = unname(block_labels[block_levels])
  )
]

lfc_dt[
  ,
  gene_name := factor(
    gene_name,
    levels = levels(plot_dt$gene_name)
  )
]

lfc_dt[
  ,
  perturbation := factor(
    perturbation,
    levels = c(
      "IK1",
      "ERG CRISPRi"
    )
  )
]

## Use a symmetric LFC scale.
## Cap extreme values so one gene does not dominate the color range.
lfc_lim <- max(
  abs(lfc_dt$log2FC),
  na.rm = TRUE
)

lfc_lim <- min(
  lfc_lim,
  5
)

lfc_dt[
  ,
  log2FC_plot := pmax(
    pmin(log2FC, lfc_lim),
    -lfc_lim
  )
]

fwrite(
  lfc_dt,
  file.path(
    srcdir,
    "Figure7_IK1_ERG_120_concordant_LFC_annotation.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## LEFT: IK1 and ERG CRISPRi defining effects
## ------------------------------------------------------------

p_lfc <- ggplot(
  lfc_dt,
  aes(
    x = perturbation,
    y = gene_name,
    fill = log2FC_plot
  )
) +
  geom_tile(
    linewidth = 0.15
  ) +
  facet_grid(
    block_label ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D94841",
    midpoint = 0,
    limits = c(
      -lfc_lim,
      lfc_lim
    ),
    name = "log2FC"
  ) +
  scale_y_discrete(
    labels = function(x) x
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 9.5,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 5.5,
      color = "black"
    ),
    axis.ticks = element_blank(),
    axis.line = element_blank(),

    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 9.5,
      hjust = 1
    ),

    panel.spacing.y = grid::unit(
      0.25,
      "lines"
    ),

    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),

    legend.position = "bottom",
    legend.key.width = grid::unit(
      1.0,
      "cm"
    ),

    plot.margin = margin(
      6, 2, 6, 6
    )
  )

## ------------------------------------------------------------
## RIGHT: ERG-ERT2 rescue expression
## ------------------------------------------------------------

p_expr <- ggplot(
  plot_dt,
  aes(
    x = condition,
    y = gene_name,
    fill = zscore
  )
) +
  geom_tile(
    linewidth = 0.15
  ) +
  facet_grid(
    block_label ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D94841",
    midpoint = 0,
    limits = c(
      -2.5,
      2.5
    ),
    name = "Row z-score"
  ) +
  scale_y_discrete(
    labels = NULL
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 9.5,
      color = "black"
    ),

    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),

    strip.background = element_blank(),
    strip.text.y = element_blank(),

    panel.spacing.y = grid::unit(
      0.25,
      "lines"
    ),

    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),

    legend.position = "bottom",
    legend.key.width = grid::unit(
      1.0,
      "cm"
    ),

    plot.margin = margin(
      6, 6, 6, 2
    )
  )

## ------------------------------------------------------------
## Combine
## ------------------------------------------------------------

p <- p_lfc + p_expr +
  plot_layout(
    widths = c(
      2.6,
      6
    ),
    guides = "keep"
  )

ggsave(
  file.path(
    outdir,
    "Figure7_IK1_ERG_120_concordant_rescue_heatmap_with_CRISPRi.pdf"
  ),
  p,
  width = 9.0,
  height = 12.0,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7_IK1_ERG_120_concordant_rescue_heatmap_with_CRISPRi.png"
  ),
  p,
  width = 9.0,
  height = 12.0,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("\n===== FINAL COUNTS =====\n")

print(
  genes[
    ,
    .N,
    by = rescue_block
  ][
    order(
      match(
        rescue_block,
        block_levels
      )
    )
  ]
)

cat(
  "\nGenes plotted:",
  uniqueN(plot_dt$gene_name),
  "\n"
)

cat(
  "LFC color limit: +/-",
  lfc_lim,
  "\n"
)

cat(
  "\nWritten:\n",
  file.path(
    outdir,
    "Figure7_IK1_ERG_120_concordant_rescue_heatmap_with_CRISPRi.pdf"
  ),
  "\n"
)
