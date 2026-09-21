#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- paste0(
  "output/figure8/source_data/",
  "Figure7_ERG_CRISPRi_GSEA_primary.tsv.gz"
)

outdir <- "output/supplemental_figure10"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

x <- fread(infile)

sig <- x[
  !is.na(padj) &
    padj < 0.05
]

up <- sig[
  NES > 0
][order(padj, -NES)][1:min(.N, 8)]

down <- sig[
  NES < 0
][order(padj, NES)][1:min(.N, 8)]

plot_dt <- rbind(
  up,
  down,
  fill = TRUE
)

plot_dt[, pathway_label := gsub(
  "_",
  " ",
  pathway
)]

plot_dt[, pathway_label := factor(
  pathway_label,
  levels = rev(pathway_label)
)]

p <- ggplot(
  plot_dt,
  aes(
    x = NES,
    y = pathway_label
  )
) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.4
  ) +
  geom_point(
    aes(
      size = size,
      color = -log10(padj)
    )
  ) +
  labs(
    x = "Normalized enrichment score",
    y = NULL,
    size = "Gene set size",
    color = expression(-log[10] * " FDR")
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.y = element_text(size = 8),
    legend.position = "right"
  )

ggsave(
  file.path(
    outdir,
    "FigureS10I_ERG_CRISPRi_GSEA.pdf"
  ),
  p,
  width = 6.3,
  height = 4.6,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "FigureS10I_ERG_CRISPRi_GSEA.png"
  ),
  p,
  width = 6.3,
  height = 4.6,
  units = "in",
  dpi = 300
)

fwrite(
  plot_dt,
  file.path(
    srcdir,
    "FigureS10I_ERG_CRISPRi_GSEA.tsv"
  ),
  sep = "\t"
)
