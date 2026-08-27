#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(stringr)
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

clean_pathway <- function(z) {
  z <- sub("^HALLMARK_", "", z)
  z <- sub("^REACTOME_", "", z)
  z <- sub("^KEGG_", "", z)
  z <- sub("^WP_", "", z)
  z <- sub("^PID_", "", z)
  gsub("_", " ", z)
}

x[, pathway_label := clean_pathway(pathway)]

down <- x[
  NES < 0
][order(padj, NES)][1:min(.N, 8)]

up <- x[
  NES > 0
][order(padj, -NES)][1:min(.N, 8)]

plot_dt <- rbindlist(
  list(down, up),
  use.names = TRUE,
  fill = TRUE
)

plot_dt[
  ,
  direction := fifelse(
    NES > 0,
    "Up",
    "Down"
  )
]

plot_dt[
  ,
  pathway_label := str_wrap(
    pathway_label,
    width = 30
  )
]

setorder(
  plot_dt,
  NES
)

plot_dt[
  ,
  pathway_label := factor(
    pathway_label,
    levels = pathway_label
  )
]

fwrite(
  plot_dt,
  file.path(
    srcdir,
    "Figure7E_ERG_CRISPRi_GSEA.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  plot_dt,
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
    linewidth = 0.5,
    color = "black"
  ) +
  scale_fill_manual(
    values = c(
      "Down" = "#4C78B8",
      "Up" = "#D64B32"
    ),
    guide = "none"
  ) +
  labs(
    x = "NES",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(
      size = 9,
      color = "black",
      lineheight = 0.9
    ),
    axis.text.x = element_text(
      size = 10,
      color = "black"
    ),
    axis.title.x = element_text(
      size = 11
    ),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.7
    ),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(
  file.path(
    outdir,
    "Figure7E_ERG_CRISPRi_GSEA.pdf"
  ),
  p,
  width = 5.8,
  height = 5.8,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7E_ERG_CRISPRi_GSEA.png"
  ),
  p,
  width = 5.8,
  height = 5.8,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat(
  "Down pathways: ", nrow(down), "\n",
  "Up pathways: ", nrow(up), "\n",
  sep = ""
)
