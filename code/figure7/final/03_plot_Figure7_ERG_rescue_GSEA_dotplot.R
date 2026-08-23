#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/figure7/source_data/Figure7_ERG_rescue_GSEA_significant_reversals.tsv"
outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

dt <- fread(infile)

dt <- dt[
  significant_high_reversal == TRUE &
    is.finite(IK1_NES) &
    is.finite(rescue_high_NES)
]

dt[
  ,
  direction := fifelse(
    IK1_NES < 0,
    "Down",
    "Up"
  )
]

clean_pathway <- function(x) {
  x <- sub("^HALLMARK_", "", x)
  x <- sub("^REACTOME_", "", x)
  x <- sub("^KEGG_", "", x)
  x <- sub("^WP_", "", x)
  x <- sub("^PID_", "", x)
  gsub("_", " ", x)
}

dt[, pathway_label := clean_pathway(pathway)]

long <- rbindlist(
  list(
    dt[, .(
      pathway,
      pathway_label,
      direction,
      condition = "IK1",
      NES = IK1_NES,
      FDR = IK1_padj
    )],
    dt[, .(
      pathway,
      pathway_label,
      direction,
      condition = "ERG-low",
      NES = rescue_low_NES,
      FDR = rescue_low_padj
    )],
    dt[, .(
      pathway,
      pathway_label,
      direction,
      condition = "ERG-high",
      NES = rescue_high_NES,
      FDR = rescue_high_padj
    )]
  )
)

long[
  ,
  condition := factor(
    condition,
    levels = c("IK1", "ERG-low", "ERG-high")
  )
]

long[
  ,
  direction := factor(
    direction,
    levels = c("Down", "Up")
  )
]

long[, neglog10FDR := -log10(pmax(FDR, 1e-300))]
long[, absNES := abs(NES)]

ord <- dt[
  order(
    factor(direction, levels = c("Down", "Up")),
    IK1_padj,
    -abs(IK1_NES)
  ),
  pathway_label
]

long[
  ,
  pathway_label := factor(
    pathway_label,
    levels = rev(unique(ord))
  )
]

fwrite(
  long,
  file.path(
    srcdir,
    "Figure7_ERG_rescue_GSEA_dotplot.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  long,
  aes(
    x = condition,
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
  facet_grid(
    . ~ direction,
    scales = "free_y",
    space = "free"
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
    range = c(2.5, 7),
    name = "|NES|"
  ) +
  labs(
    x = NULL,
    y = "Pathway"
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(
      fill = "grey92",
      color = "black",
      linewidth = 0.7
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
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
      angle = 45,
      hjust = 1,
      size = 10,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 8.5,
      color = "black"
    ),
    axis.title.y = element_text(
      size = 11
    ),
    legend.position = "right"
  )

ggsave(
  file.path(
    outdir,
    "Figure7F_ERG_rescue_GSEA_dotplot.pdf"
  ),
  p,
  width = 7.2,
  height = 6.8,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7F_ERG_rescue_GSEA_dotplot.png"
  ),
  p,
  width = 7.2,
  height = 6.8,
  units = "in",
  dpi = 300
)

cat(
  "Down in IK1:",
  dt[direction == "Down", .N],
  "\nUp in IK1:",
  dt[direction == "Up", .N],
  "\n"
)
