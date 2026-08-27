#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

class_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

d <- fread(class_file)

d <- d[
  IK1_ERG_class %in% c(
    "Concordant down",
    "Concordant up"
  )
]

d[
  ,
  rescue_block := fcase(
    IK1_ERG_class == "Concordant down" &
      rescue_high_expected == TRUE,
    "Shared down - rescued",

    IK1_ERG_class == "Concordant down" &
      rescue_high_expected == FALSE,
    "Shared down - not rescued",

    IK1_ERG_class == "Concordant up" &
      rescue_high_expected == TRUE,
    "Shared up - rescued",

    IK1_ERG_class == "Concordant up" &
      rescue_high_expected == FALSE,
    "Shared up - not rescued"
  )
]

block_levels <- c(
  "Shared down - rescued",
  "Shared down - not rescued",
  "Shared up - rescued",
  "Shared up - not rescued"
)

block_labels <- c(
  "Shared down - rescued" =
    "Shared down, rescued (n=23)",
  "Shared down - not rescued" =
    "Shared down, not rescued (n=62)",
  "Shared up - rescued" =
    "Shared up, rescued (n=15)",
  "Shared up - not rescued" =
    "Shared up, not rescued (n=20)"
)

gene_order <- rbindlist(
  lapply(
    block_levels,
    function(bl) {

      g <- copy(
        d[rescue_block == bl]
      )

      if (bl == "Shared down - rescued") {
        setorder(
          g,
          -rescue_high_log2FC
        )
      }

      if (bl == "Shared down - not rescued") {
        setorder(
          g,
          ERG_log2FC
        )
      }

      if (bl == "Shared up - rescued") {
        setorder(
          g,
          rescue_high_log2FC
        )
      }

      if (bl == "Shared up - not rescued") {
        setorder(
          g,
          -ERG_log2FC
        )
      }

      g[, .(
        gene_name,
        rescue_block
      )]
    }
  )
)

d[
  ,
  gene_name := factor(
    gene_name,
    levels = rev(gene_order$gene_name)
  )
]

d[
  ,
  block_label := factor(
    block_labels[rescue_block],
    levels = unname(
      block_labels[block_levels]
    )
  )
]

plot_dt <- rbindlist(
  list(
    d[, .(
      gene_name,
      block_label,
      perturbation = "IK1",
      log2FC = IK1_log2FC
    )],
    d[, .(
      gene_name,
      block_label,
      perturbation = "ERG CRISPRi",
      log2FC = ERG_log2FC
    )]
  )
)

plot_dt[
  ,
  perturbation := factor(
    perturbation,
    levels = c(
      "IK1",
      "ERG CRISPRi"
    )
  )
]

plot_dt[
  ,
  log2FC_plot := pmax(
    pmin(log2FC, 5),
    -5
  )
]

fwrite(
  plot_dt,
  file.path(
    srcdir,
    "Figure7_IK1_ERG_120_perturbation_strip.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  plot_dt,
  aes(
    x = perturbation,
    y = gene_name,
    fill = log2FC_plot
  )
) +
  geom_tile() +
  facet_grid(
    block_label ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D94841",
    midpoint = 0,
    limits = c(-5, 5),
    name = "log2FC"
  ) +
  scale_y_discrete(
    labels = NULL
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 10,
      color = "black"
    ),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 9.5
    ),
    panel.spacing.y = grid::unit(
      0.25,
      "lines"
    ),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),
    legend.position = "right"
  )

ggsave(
  file.path(
    outdir,
    "Figure7_IK1_ERG_120_perturbation_strip.pdf"
  ),
  p,
  width = 3.2,
  height = 12,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7_IK1_ERG_120_perturbation_strip.png"
  ),
  p,
  width = 3.2,
  height = 12,
  units = "in",
  dpi = 300,
  bg = "white"
)
