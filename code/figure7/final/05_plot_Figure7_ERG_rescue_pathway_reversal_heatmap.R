#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/supplemental_tables/Table_S12_ERG_rescue_pathways.tsv.gz"
outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

x <- fread(infile)

x <- x[significant_high_reversal == TRUE]

x[
  ,
  rescue_group := fifelse(
    significant_low_reversal == TRUE,
    "Both-dose rescue",
    "High-dose rescue"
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

x[, pathway_label := clean_pathway(pathway)]

x[
  ,
  reversal_strength := abs(IK1_NES) + abs(rescue_high_NES)
]

x[
  ,
  direction_order := fifelse(
    IK1_NES < 0 & rescue_high_NES > 0,
    1L,
    fifelse(
      IK1_NES > 0 & rescue_high_NES < 0,
      2L,
      3L
    )
  )
]

x[
  ,
  rescue_group_order := fifelse(
    rescue_group == "Both-dose rescue",
    1L,
    2L
  )
]

setorder(
  x,
  direction_order,
  rescue_group_order,
  -reversal_strength
)

x[
  ,
  pathway_label := factor(
    pathway_label,
    levels = rev(pathway_label)
  )
]

long <- rbindlist(list(
  x[, .(
    pathway,
    pathway_label,
    rescue_group,
    condition = "IK1",
    NES = IK1_NES,
    FDR = IK1_padj
  )],
  x[, .(
    pathway,
    pathway_label,
    rescue_group,
    condition = "ERG-low",
    NES = rescue_low_NES,
    FDR = rescue_low_padj
  )],
  x[, .(
    pathway,
    pathway_label,
    rescue_group,
    condition = "ERG-high",
    NES = rescue_high_NES,
    FDR = rescue_high_padj
  )]
))

long[
  ,
  condition := factor(
    condition,
    levels = c(
      "IK1",
      "ERG-low",
      "ERG-high"
    )
  )
]

long[
  ,
  neglog10FDR := pmin(
    -log10(pmax(FDR, 1e-300)),
    15
  )
]

fwrite(
  long,
  file.path(
    srcdir,
    "Figure7_ERG_rescue_pathway_reversal_heatmap.tsv"
  ),
  sep = "\t"
)

lim <- max(abs(long$NES), na.rm = TRUE)

p <- ggplot(
  long,
  aes(
    x = condition,
    y = pathway_label
  )
) +
  geom_tile(
    aes(fill = NES),
    color = "white",
    linewidth = 0.7
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#E64B3C",
    midpoint = 0,
    limits = c(-lim, lim),
    name = "NES"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(
      size = 11,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 9,
      color = "black"
    ),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.7
    ),
    legend.position = "right",
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(
  file.path(
    outdir,
    "Figure7F_ERG_rescue_pathway_reversal_heatmap.pdf"
  ),
  p,
  width = 7.2,
  height = 8.6,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7F_ERG_rescue_pathway_reversal_heatmap.png"
  ),
  p,
  width = 7.2,
  height = 8.6,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat(
  "Both-dose rescue:",
  x[rescue_group == "Both-dose rescue", .N],
  "\n"
)

cat(
  "High-dose rescue:",
  x[rescue_group == "High-dose rescue", .N],
  "\n"
)
