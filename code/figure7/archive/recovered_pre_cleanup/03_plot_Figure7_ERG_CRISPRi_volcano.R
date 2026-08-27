suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

infile <- "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
outdir <- "output/figure7/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

d <- fread(infile)

gene_col <- intersect(
  c("gene_name", "Gene", "gene", "symbol", "GeneName"),
  names(d)
)[1]

lfc_col <- intersect(
  c("log2FoldChange", "log2FC", "logFC"),
  names(d)
)[1]

padj_col <- intersect(
  c("padj", "FDR", "adj.P.Val"),
  names(d)
)[1]

stopifnot(
  !is.na(gene_col),
  !is.na(lfc_col),
  !is.na(padj_col)
)

setnames(
  d,
  c(gene_col, lfc_col, padj_col),
  c("gene_name", "log2FC", "padj")
)

d <- d[
  is.finite(log2FC) &
  !is.na(padj)
]

min_nonzero <- min(
  d$padj[d$padj > 0],
  na.rm = TRUE
)

d[
  padj <= 0 | !is.finite(padj),
  padj := min_nonzero / 10
]

d[, neglog10_padj := -log10(padj)]

## ------------------------------------------------------------
## DEG definition
## ------------------------------------------------------------

d[, DEG := "NS"]

d[
  padj < 0.05 &
  log2FC <= -1,
  DEG := "Down"
]

d[
  padj < 0.05 &
  log2FC >= 1,
  DEG := "Up"
]

d[, DEG := factor(
  DEG,
  levels = c("NS", "Down", "Up")
)]

n_down <- d[DEG == "Down", .N]
n_up   <- d[DEG == "Up", .N]

cat("\n===== DEG COUNTS =====\n")
cat("Down:", n_down, "\n")
cat("Up:", n_up, "\n")

legend_labels <- c(
  "Down" = sprintf("Down (n = %d)", n_down),
  "Up"   = sprintf("Up (n = %d)", n_up)
)

## ------------------------------------------------------------
## Labels
## ------------------------------------------------------------

n_top_each_side <- 6L

top_down <- d[
  DEG == "Down" &
  !is.na(gene_name) &
  gene_name != ""
][
  order(padj, log2FC)
][
  seq_len(min(.N, n_top_each_side))
]

top_up <- d[
  DEG == "Up" &
  !is.na(gene_name) &
  gene_name != ""
][
  order(padj, -log2FC)
][
  seq_len(min(.N, n_top_each_side))
]

mechanistic_genes <- c(
  "ERG",
  "ITGA6",
  "CD34",
  "IL6R",
  "CCND2",
  "NRP1",
  "INPP4B"
)

mechanistic <- d[
  gene_name %chin% mechanistic_genes
]

lab <- unique(
  rbindlist(
    list(
      top_down,
      top_up,
      mechanistic
    ),
    use.names = TRUE,
    fill = TRUE
  ),
  by = "gene_name"
)

lab[, label_source := fifelse(
  gene_name %chin% mechanistic_genes,
  "Mechanistic gene",
  "Top DEG"
)]

cat("\n===== LABELED GENES =====\n")
print(
  lab[
    order(log2FC),
    .(
      gene_name,
      log2FC,
      padj,
      DEG,
      label_source
    )
  ]
)

cols <- c(
  "Down" = "#3C78D8",
  "Up"   = "#E74C3C"
)

## ------------------------------------------------------------
## Plot
## NO ALPHA ANYWHERE
## ------------------------------------------------------------

p <- ggplot() +

  ## grey background FIRST
  geom_point(
    data = d[DEG == "NS"],
    aes(
      x = log2FC,
      y = neglog10_padj
    ),
    colour = "grey82",
    size = 1.25,
    shape = 16
  ) +

  ## significant points SECOND
  geom_point(
    data = d[DEG == "Down"],
    aes(
      x = log2FC,
      y = neglog10_padj,
      colour = DEG
    ),
    size = 1.45,
    shape = 16
  ) +

  geom_point(
    data = d[DEG == "Up"],
    aes(
      x = log2FC,
      y = neglog10_padj,
      colour = DEG
    ),
    size = 1.45,
    shape = 16
  ) +

  geom_vline(
    xintercept = c(-1, 1),
    linewidth = 0.45,
    linetype = "dashed",
    colour = "black"
  ) +

  geom_hline(
    yintercept = -log10(0.05),
    linewidth = 0.45,
    linetype = "dashed",
    colour = "black"
  ) +

  geom_text_repel(
    data = lab,
    aes(
      x = log2FC,
      y = neglog10_padj,
      label = gene_name
    ),
    colour = "black",
    size = 3.5,
    box.padding = 0.35,
    point.padding = 0.20,
    min.segment.length = 0,
    segment.colour = "black",
    segment.size = 0.3,
    max.overlaps = Inf,
    seed = 123
  ) +

  scale_colour_manual(
    values = cols,
    breaks = c("Down", "Up"),
    labels = c(
      legend_labels["Down"],
      legend_labels["Up"]
    ),
    name = NULL,
    drop = FALSE
  ) +

  guides(
    colour = guide_legend(
      override.aes = list(
        size = 3,
        shape = 16
      )
    )
  ) +

  labs(
    title = "ERG CRISPRi transcriptional response",
    x = "ERG CRISPRi log2 fold change",
    y = expression(-log[10]("adjusted P"))
  ) +

  theme_classic(base_size = 12) +

  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    ),

    axis.line = element_blank(),

    axis.text = element_text(
      colour = "black"
    ),

    axis.title = element_text(
      colour = "black"
    ),

    plot.title = element_text(
      face = "bold",
      size = 15
    ),

    legend.position = "right",

    legend.background = element_blank(),
    legend.key = element_blank(),

    legend.text = element_text(
      colour = "black",
      size = 10
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7_03_ERG_CRISPRi_volcano.pdf"
  ),
  p,
  width = 5.5,
  height = 5.0,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_03_ERG_CRISPRi_volcano.png"
  ),
  p,
  width = 5.5,
  height = 5.0,
  dpi = 400,
  bg = "white"
)

cat("\n03 complete.\n")
