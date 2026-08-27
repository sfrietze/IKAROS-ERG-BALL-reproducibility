suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

infile <- "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
outdir <- "output/figure7/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

x <- fread(infile)

cat("Columns:\n")
print(names(x))

# Harmonize gene-name column
if ("gene_name" %in% names(x)) {
  x[, gene := gene_name]
} else if ("Gene" %in% names(x)) {
  x[, gene := Gene]
} else {
  stop("Cannot identify gene-name column")
}

x[, neglog10padj := -log10(pmax(padj, 1e-300))]

x[, class := fifelse(
  !is.na(padj) & padj < 0.05 & log2FoldChange > 0,
  "Up",
  fifelse(
    !is.na(padj) & padj < 0.05 & log2FoldChange < 0,
    "Down",
    "NS"
  )
)]

cat("\n===== DEG COUNTS =====\n")
print(x[, .N, by = class])

label_genes <- c(
  "ERG", "ITGA6", "CD34", "IL6R",
  "CCND2", "INPP4B", "NRP1"
)

lab <- x[gene %in% label_genes]

p <- ggplot(
  x,
  aes(
    x = log2FoldChange,
    y = neglog10padj
  )
) +
  geom_point(
    aes(color = class),
    size = 1.25,
    alpha = 0.75
  ) +
  scale_color_manual(
    values = c(
      "Down" = "#3C78D8",
      "NS"   = "grey80",
      "Up"   = "#E64B35"
    ),
    breaks = c("Down", "Up"),
    name = NULL
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.35,
    linetype = 2
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linewidth = 0.35,
    linetype = 2
  ) +
  geom_text_repel(
    data = lab,
    aes(label = gene),
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.2
  ) +
  labs(
    x = "ERG CRISPRi log2 fold change",
    y = expression(-log[10]("adjusted P")),
    title = "ERG CRISPRi transcriptional response"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(outdir, "Figure7_03_ERG_CRISPRi_volcano.pdf"),
  p,
  width = 4.5,
  height = 4.2
)

ggsave(
  file.path(outdir, "Figure7_03_ERG_CRISPRi_volcano.png"),
  p,
  width = 4.5,
  height = 4.2,
  dpi = 400
)

cat("\n03 complete.\n")
