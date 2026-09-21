#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

infile <- paste0(
  "output/figure8/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

outdir <- "output/figure8/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

x <- fread(infile)

stopifnot(all(c(
  "gene_name",
  "IK1_log2FC",
  "ERG_log2FC",
  "IK1_ERG_class"
) %in% names(x)))

## ------------------------------------------------------------
## Canonical classes
## ------------------------------------------------------------

x[
  ,
  plot_class := fcase(
    IK1_ERG_class == "Concordant down",
    "Concordant down",

    IK1_ERG_class == "Concordant up",
    "Concordant up",

    IK1_ERG_class %chin% c(
      "Opposite: IK1 down / ERG up",
      "Opposite: IK1 up / ERG down"
    ),
    "Opposite",

    default = "Other"
  )
]

counts <- x[
  plot_class != "Other",
  .N,
  by = plot_class
]

cat("\n===== CANONICAL FIGURE 7E COUNTS =====\n")
print(counts)

n_down <- x[plot_class == "Concordant down", .N]
n_up   <- x[plot_class == "Concordant up", .N]
n_opp  <- x[plot_class == "Opposite", .N]

stopifnot(
  n_down == 85L,
  n_up   == 35L,
  n_opp  == 22L
)

## ------------------------------------------------------------
## Spearman correlation across finite transcriptome
## ------------------------------------------------------------

z <- x[
  is.finite(IK1_log2FC) &
  is.finite(ERG_log2FC)
]

rho <- cor(
  z$IK1_log2FC,
  z$ERG_log2FC,
  method = "spearman",
  use = "complete.obs"
)

## ------------------------------------------------------------
## Labels
## ------------------------------------------------------------

label_genes <- c(
  ## concordant down
  "CD34",
  "IL6R",
  "ERG",
  "ITGA6",

  ## concordant up
  "BACH2",
  "SPIB",
  "ETS1",

  ## opposite
  "MPO",
  "RAG1",
  "MS4A1",
  "BAALC"
)

lab <- x[
  gene_name %chin% label_genes &
  plot_class != "Other"
]

## ------------------------------------------------------------
## Draw order:
## gray first, colored classes on top
## ------------------------------------------------------------

other <- x[
  plot_class == "Other" &
  is.finite(IK1_log2FC) &
  is.finite(ERG_log2FC)
]

highlight <- x[
  plot_class != "Other" &
  is.finite(IK1_log2FC) &
  is.finite(ERG_log2FC)
]

highlight[
  ,
  plot_class := factor(
    plot_class,
    levels = c(
      "Concordant down",
      "Concordant up",
      "Opposite"
    )
  )
]

legend_labels <- c(
  "Concordant down" =
    sprintf("Concordant down (n = %d)", n_down),

  "Concordant up" =
    sprintf("Concordant up (n = %d)", n_up),

  "Opposite" =
    sprintf("Opposite (n = %d)", n_opp)
)

p <- ggplot() +

  geom_hline(
    yintercept = 0,
    linewidth = 0.6,
    color = "grey65"
  ) +

  geom_vline(
    xintercept = 0,
    linewidth = 0.6,
    color = "grey65"
  ) +

  geom_point(
    data = other,
    aes(
      x = IK1_log2FC,
      y = ERG_log2FC
    ),
    size = 1.8,
    alpha = 0.75,
    color = "grey78"
  ) +

  geom_point(
    data = highlight,
    aes(
      x = IK1_log2FC,
      y = ERG_log2FC,
      color = plot_class
    ),
    size = 2.5,
    alpha = 0.95
  ) +

  geom_text_repel(
    data = lab,
    aes(
      x = IK1_log2FC,
      y = ERG_log2FC,
      label = gene_name
    ),
    size = 4.2,
    box.padding = 0.25,
    point.padding = 0.15,
    min.segment.length = 0,
    max.overlaps = Inf,
    segment.size = 0.4,
    seed = 1,
    color = "black"
  ) +

  annotate(
    "text",
    x = Inf,
    y = -Inf,
    label = sprintf("Spearman rho = %.2f", rho),
    hjust = 1.05,
    vjust = -0.7,
    size = 4.2
  ) +

  scale_color_manual(
    values = c(
      "Concordant down" = "#3778BF",
      "Concordant up"   = "#E74C3C",
      "Opposite"        = "#B05AA0"
    ),
    labels = legend_labels,
    drop = FALSE
  ) +

  labs(
    x = "IK1 induction log2 fold change",
    y = "ERG CRISPRi log2 fold change",
    color = NULL
  ) +

  theme_classic(base_size = 15) +

  theme(
    legend.position = "top",
    legend.justification = "left",
    axis.title = element_text(size = 17),
    axis.text = element_text(size = 13),
    legend.text = element_text(size = 13)
  )

ggsave(
  file.path(
    outdir,
    "Figure8E_IK1_ERG_CRISPRi_concordance.pdf"
  ),
  p,
  width = 7.0,
  height = 7.5
)

ggsave(
  file.path(
    outdir,
    "Figure8E_IK1_ERG_CRISPRi_concordance.png"
  ),
  p,
  width = 7.0,
  height = 7.5,
  dpi = 300
)

## ------------------------------------------------------------
## Canonical source table for downstream panels
## ------------------------------------------------------------

fwrite(
  x[
    ,
    .(
      gene_name,
      IK1_log2FC,
      ERG_log2FC,
      IK1_ERG_class,
      plot_class
    )
  ],
  file.path(
    outdir,
    "source_data/Figure8E_IK1_ERG_CRISPRi_concordance.tsv"
  ),
  sep = "\t"
)

cat(
  "\nCanonical Figure 7E:\n",
  "  Concordant down =", n_down, "\n",
  "  Concordant up   =", n_up, "\n",
  "  Opposite        =", n_opp, "\n",
  "  Concordant total =", n_down + n_up, "\n",
  sep = ""
)
