suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

infile <- "output/figure7/source_data/Figure7_IK1_ERG_CRISPRi_transcriptome_concordance.tsv.gz"
outdir <- "output/figure7/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

d <- fread(infile)

stopifnot(
  all(
    c(
      "gene_name",
      "IK1_log2FC",
      "ERG_log2FC",
      "IK1_class",
      "ERG_class"
    ) %in% names(d)
  )
)

d <- d[
  is.finite(IK1_log2FC) &
  is.finite(ERG_log2FC)
]

d[, class := "Other"]

d[
  IK1_class == "Down" &
  ERG_class == "Down",
  class := "Down in both"
]

d[
  IK1_class == "Up" &
  ERG_class == "Up",
  class := "Up in both"
]

d[, class := factor(
  class,
  levels = c(
    "Other",
    "Down in both",
    "Up in both"
  )
)]

n_down <- d[class == "Down in both", .N]
n_up   <- d[class == "Up in both", .N]

cat("\n===== CONCORDANT COUNTS =====\n")
cat("Down in both:", n_down, "\n")
cat("Up in both:", n_up, "\n")

legend_labels <- c(
  "Down in both" =
    sprintf("Down in both (n = %d)", n_down),

  "Up in both" =
    sprintf("Up in both (n = %d)", n_up)
)

## ------------------------------------------------------------
## Objective labels
## ------------------------------------------------------------

curated_genes <- c(
  ## Concordant-down: central mechanistic genes
  "ERG",
  "ITGA6",
  "CD34",
  "IL6R",
  "NRP1",
  "INPP4B",
  "PLVAP",
  "SLCO2B1",

  ## Concordant-up: high-ranking interpretable genes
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
  gene_name %chin% curated_genes
]

cat("\n===== LABELS =====\n")
print(
  lab[
    ,
    .(
      gene_name,
      IK1_log2FC,
      ERG_log2FC,
      class
    )
  ]
)

cols <- c(
  "Down in both" = "#3C78D8",
  "Up in both"   = "#E74C3C"
)

## ------------------------------------------------------------
## Plot
## IMPORTANT:
## grey points are layer 1 ONLY
## blue/red are layer 2 and 3
## NO ALPHA
## ------------------------------------------------------------

p <- ggplot() +

  geom_hline(
    yintercept = 0,
    linewidth = 0.45,
    colour = "black"
  ) +

  geom_vline(
    xintercept = 0,
    linewidth = 0.45,
    colour = "black"
  ) +

  ## BACKGROUND FIRST
  geom_point(
    data = d[class == "Other"],
    aes(
      x = IK1_log2FC,
      y = ERG_log2FC
    ),
    colour = "grey82",
    size = 1.15,
    shape = 16
  ) +

  ## BLUE SECOND
  geom_point(
    data = d[class == "Down in both"],
    aes(
      x = IK1_log2FC,
      y = ERG_log2FC,
      colour = class
    ),
    size = 1.45,
    shape = 16
  ) +

  ## RED THIRD
  geom_point(
    data = d[class == "Up in both"],
    aes(
      x = IK1_log2FC,
      y = ERG_log2FC,
      colour = class
    ),
    size = 1.45,
    shape = 16
  ) +

  geom_text_repel(
    data = lab,
    aes(
      x = IK1_log2FC,
      y = ERG_log2FC,
      label = gene_name
    ),
    colour = "black",
    size = 3.3,
    min.segment.length = 0,
    segment.colour = "black",
    segment.size = 0.3,
    box.padding = 0.35,
    point.padding = 0.20,
    max.overlaps = Inf,
    seed = 123
  ) +

  scale_colour_manual(
    values = cols,
    breaks = c(
      "Down in both",
      "Up in both"
    ),
    labels = c(
      legend_labels["Down in both"],
      legend_labels["Up in both"]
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
    title = "ERG loss phenocopies a subset of the IK1 response",
    x = "IK1 induction log2 fold change",
    y = "ERG CRISPRi log2 fold change"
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
    legend.key = element_blank()
  )

ggsave(
  file.path(
    outdir,
    "Figure7_04_IK1_ERG_concordance.pdf"
  ),
  p,
  width = 5.5,
  height = 5.0,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_04_IK1_ERG_concordance.png"
  ),
  p,
  width = 5.5,
  height = 5.0,
  dpi = 400,
  bg = "white"
)

cat("\n04 complete.\n")
