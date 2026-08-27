#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

infile <- paste0(
  "output/figure7/source_data/",
  "Figure7_PDX2_IK1_vs_CON_DESeq2.tsv.gz"
)

outdir <- "output/figure7/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

d <- fread(infile)

stopifnot(
  all(c(
    "Gene",
    "log2FoldChange",
    "padj"
  ) %in% names(d))
)

d[
  ,
  gene_name := Gene
]

d[
  ,
  plot_padj := pmax(
    padj,
    1e-300,
    na.rm = TRUE
  )
]

d[
  ,
  neglog10_padj := -log10(plot_padj)
]

d[
  ,
  DEG_class := fifelse(
    !is.na(padj) &
      padj < 0.05 &
      log2FoldChange >= 1,
    "Up",
    fifelse(
      !is.na(padj) &
        padj < 0.05 &
        log2FoldChange <= -1,
      "Down",
      "Not significant"
    )
  )
]

cat("\n===== PDX2 IK1 VOLCANO COUNTS =====\n")
print(d[, .N, by = DEG_class])

n_up <- d[DEG_class == "Up", .N]
n_down <- d[DEG_class == "Down", .N]

## ------------------------------------------------------------
## Curated labels
## ------------------------------------------------------------

label_genes <- c(
  "ERG",
  "ITGA6",
  "CD34",
  "IL6R",
  "NRP1",
  "INPP4B",
  "PLVAP",
  "SLCO2B1",
  "SMIM14",
  "FMNL1",
  "CHI3L2",
  "ATP2A3",
  "P2RX5",
  "ETS1",
  "SPIB",
  "BACH2"
)

lab <- d[
  gene_name %chin% label_genes &
    DEG_class != "Not significant"
]

## ------------------------------------------------------------
## Plot
## ------------------------------------------------------------

cols <- c(
  "Down" = "#3C78B5",
  "Not significant" = "grey75",
  "Up" = "#D95F5F"
)

p <- ggplot(
  d,
  aes(
    x = log2FoldChange,
    y = neglog10_padj,
    colour = DEG_class
  )
) +

  geom_point(
    data = d[DEG_class == "Not significant"],
    size = 1.2,
    colour = "grey75"
  ) +

  geom_point(
    data = d[DEG_class == "Down"],
    size = 1.5
  ) +

  geom_point(
    data = d[DEG_class == "Up"],
    size = 1.5
  ) +

  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    linewidth = 0.45,
    colour = "black"
  ) +

  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.45,
    colour = "black"
  ) +

  geom_text_repel(
    data = lab,
    aes(
      label = gene_name
    ),
    size = 3.2,
    colour = "black",
    box.padding = 0.35,
    point.padding = 0.25,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 1
  ) +

  scale_colour_manual(
    values = cols,
    breaks = c(
      "Down",
      "Up",
      "Not significant"
    ),
    labels = c(
      paste0("Down (n = ", n_down, ")"),
      paste0("Up (n = ", n_up, ")"),
      "Not significant"
    ),
    drop = FALSE
  ) +

  labs(
    title = "PDX2 IK1 induction",
    subtitle = "IK1 vs control",
    x = "log2 fold change",
    y = expression(-log[10]("adjusted P value")),
    colour = NULL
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
    legend.position = "right",
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 11
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7_02e_PDX2_IK1_volcano.pdf"
  ),
  p,
  width = 5.6,
  height = 4.6,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_02e_PDX2_IK1_volcano.png"
  ),
  p,
  width = 5.6,
  height = 4.6,
  dpi = 400,
  bg = "white"
)

fwrite(
  d,
  file.path(
    outdir,
    "Figure7_02e_PDX2_IK1_volcano_source_data.tsv"
  ),
  sep = "\t"
)

cat("\n02e PDX2 IK1 volcano complete.\n")
