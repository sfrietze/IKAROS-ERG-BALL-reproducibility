#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/figure7/source_data/Figure7_ERG_CRISPRi_GSEA_primary.tsv.gz"
outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

x <- fread(infile)

x <- x[
  !is.na(padj) &
    padj < 0.05 &
    is.finite(NES)
]

x[, direction_plot := fifelse(
  NES > 0,
  "Up in ERG CRISPRi",
  "Down in ERG CRISPRi"
)]

clean_pathway <- function(z) {
  z <- sub("^HALLMARK_", "", z)
  z <- sub("^REACTOME_", "", z)
  z <- sub("^KEGG_", "", z)
  z <- sub("^WP_", "", z)
  z <- sub("^PID_", "", z)
  gsub("_", " ", z)
}

x[, pathway_label := clean_pathway(pathway)]

up <- x[
  NES > 0
][order(padj, -NES)][1:min(.N, 6)]

down <- x[
  NES < 0
][order(padj, NES)][1:min(.N, 6)]

plot_dt <- rbindlist(
  list(down, up),
  use.names = TRUE,
  fill = TRUE
)

plot_dt[
  ,
  direction_plot := factor(
    direction_plot,
    levels = c(
      "Down in ERG CRISPRi",
      "Up in ERG CRISPRi"
    )
  )
]

plot_dt[, neglog10FDR := -log10(pmax(padj, 1e-300))]
plot_dt[, absNES := abs(NES)]

plot_dt[
  ,
  pathway_label := factor(
    pathway_label,
    levels = rev(unique(pathway_label))
  )
]

fwrite(
  plot_dt,
  file.path(
    srcdir,
    "Figure7D_ERG_CRISPRi_GSEA.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  plot_dt,
  aes(
    x = direction_plot,
    y = pathway_label
  )
) +
  geom_point(
    aes(
      size = absNES,
      color = neglog10FDR
    ),
    alpha = 1
  ) +
  scale_color_gradientn(
    colors = c(
      "#3B4CC0",
      "#7655C9",
      "#B23A9A",
      "#E42F55"
    ),
    name = expression(-log[10]("FDR"))
  ) +
  scale_size_continuous(
    range = c(3, 8),
    name = "|NES|"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.7
    ),
    panel.grid.major = element_line(
      color = "grey90",
      linewidth = 0.35
    ),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      size = 10,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 9,
      color = "black"
    ),
    axis.ticks = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    outdir,
    "Figure7D_ERG_CRISPRi_GSEA.pdf"
  ),
  p,
  width = 6.8,
  height = 5.4,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7D_ERG_CRISPRi_GSEA.png"
  ),
  p,
  width = 6.8,
  height = 5.4,
  units = "in",
  dpi = 300
)

cat(
  "Down pathways:", down[, .N], "\n",
  "Up pathways:", up[, .N], "\n",
  sep = ""
)
