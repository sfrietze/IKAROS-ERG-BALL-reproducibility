#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

infile <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
)

outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

x <- fread(infile)

x[, class := fifelse(
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange <= -1,
  "Down",
  fifelse(
    !is.na(padj) &
      padj < 0.05 &
      log2FoldChange >= 1,
    "Up",
    "Not significant"
  )
)]

x[, neglog10_padj := -log10(
  pmax(padj, .Machine$double.xmin)
)]

n_down <- x[class == "Down", .N]
n_up <- x[class == "Up", .N]

label_genes <- c(
  "PSTPIP2", "SELL", "PLVAP", "CTHRC1",
  "ERG", "SH3BP5", "PDGFA", "PCDH9",
  "PLAC8", "IL7R", "LCN6", "IGLC2",
  "CCND2", "NRP1", "INPP4B", "ITGA6",
  "IL6R", "CD34"
)

lab <- x[
  gene_name %chin% label_genes
]

cols <- c(
  "Down" = "#3B7DDD",
  "Up" = "#E74C3C",
  "Not significant" = "grey80"
)

p <- ggplot(
  x,
  aes(
    x = log2FoldChange,
    y = neglog10_padj,
    color = class
  )
) +
  geom_point(
    size = 1.8,
    alpha = 1
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_text_repel(
    data = lab,
    aes(label = gene_name),
    size = 3.8,
    color = "black",
    max.overlaps = Inf,
    min.segment.length = 0
  ) +
  scale_color_manual(
    values = cols,
    breaks = c("Down", "Up"),
    labels = c(
      paste0("Down (n = ", n_down, ")"),
      paste0("Up (n = ", n_up, ")")
    )
  ) +
  labs(
    x = expression("ERG CRISPRi " * log[2] * " fold change"),
    y = expression(-log[10] * "(adjusted P)"),
    color = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "right",
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    ),
    axis.line = element_blank(),
    axis.title = element_text(
      size = 12,
      color = "black"
    ),
    axis.text = element_text(
      size = 10,
      color = "black"
    ),
    legend.text = element_text(
      size = 10
    ),
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    panel.background = element_rect(
      fill = "white",
      color = NA
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7D_ERG_CRISPRi_volcano.pdf"
  ),
  p,
  width = 5.2,
  height = 4.5,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7D_ERG_CRISPRi_volcano.png"
  ),
  p,
  width = 5.2,
  height = 4.5,
  units = "in",
  dpi = 300
)

fwrite(
  x,
  file.path(
    srcdir,
    "Figure7D_ERG_CRISPRi_volcano.tsv.gz"
  ),
  sep = "\t",
  compress = "gzip"
)
