#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

outdir <- "output/figure7/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

infile <- paste0(
  "output/figure7/source_data/",
  "Figure7_directional_chromatin_specificity_statistics.tsv"
)

stopifnot(file.exists(infile))

x <- fread(infile)

## ------------------------------------------------------------
## Use the matched DOWN-module comparison from 12k
## ------------------------------------------------------------

d <- x[
  comparison == "Concordant_down_vs_other_IK1_down"
]

keep_features <- c(
  "loss_domain",
  "H3K27ac_down",
  "IKAROS_CON",
  "ERG_CON",
  "joint_IKAROS_CON_ERG_CON",
  "joint_IKAROS_CON_ERG_CON_H3K27ac_down"
)

d <- d[
  feature %in% keep_features
]

stopifnot(nrow(d) == 6L)

module_n <- unique(d$module_total)
background_n <- unique(d$background_total)

stopifnot(
  length(module_n) == 1L,
  length(background_n) == 1L
)

subtitle_text <- sprintf(
  "%d concordant-down genes vs %d other IK1-down genes",
  module_n,
  background_n
)

## ------------------------------------------------------------
## Labels
## ------------------------------------------------------------

feature_labels <- c(
  loss_domain =
    "Loss domain",

  H3K27ac_down =
    "H3K27ac-down domain",

  IKAROS_CON =
    "IKAROS-CON domain",

  ERG_CON =
    "ERG-CON domain",

  joint_IKAROS_CON_ERG_CON =
    "Joint IKAROS + ERG",

  joint_IKAROS_CON_ERG_CON_H3K27ac_down =
    "Joint IKAROS + ERG + H3K27ac down"
)

plot_order <- c(
  "Loss domain",
  "H3K27ac-down domain",
  "IKAROS-CON domain",
  "ERG-CON domain",
  "Joint IKAROS + ERG",
  "Joint IKAROS + ERG + H3K27ac down"
)

d[
  ,
  label := unname(
    feature_labels[feature]
  )
]

d[
  ,
  label := factor(
    label,
    levels = rev(plot_order)
  )
]

## ------------------------------------------------------------
## Statistics text
## ------------------------------------------------------------

d[
  ,
  stat_label := sprintf(
    "OR %.2f (95%% CI %.2f–%.2f)   FDR %.1e",
    odds_ratio,
    conf_low,
    conf_high,
    FDR
  )
]

cat("\n===== 07 FOREST DATA FROM 12k =====\n")

print(
  d[
    order(label),
    .(
      feature,
      odds_ratio,
      conf_low,
      conf_high,
      pvalue,
      FDR,
      stat_label
    )
  ]
)

## ------------------------------------------------------------
## Positions
## ------------------------------------------------------------

max_ci <- max(
  d$conf_high,
  na.rm = TRUE
)

stopifnot(is.finite(max_ci))

text_x <- max_ci * 1.12

## Need sufficient room for the statistics text on log axis
x_upper <- max_ci * 5.0

## ------------------------------------------------------------
## Plot
## No alpha/transparency
## ------------------------------------------------------------

p <- ggplot(
  d,
  aes(
    x = odds_ratio,
    y = label
  )
) +

  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.45,
    colour = "black"
  ) +

  geom_errorbar(
    aes(
      xmin = conf_low,
      xmax = conf_high
    ),
    orientation = "y",
    width = 0.14,
    linewidth = 0.65,
    colour = "black"
  ) +

  geom_point(
    size = 3.0,
    shape = 16,
    colour = "black"
  ) +

  geom_text(
    aes(
      x = text_x,
      label = stat_label
    ),
    hjust = 0,
    size = 3.1,
    colour = "black"
  ) +

  scale_x_log10(
    limits = c(
      0.8,
      x_upper
    ),
    breaks = c(
      1,
      2,
      3,
      5,
      10
    )
  ) +

  labs(
    title =
      "ERG-dependent IK1-down genes occupy remodeled\nIKAROS/ERG regulatory domains",

    subtitle = subtitle_text,

    x = "Odds ratio (log scale)",
    y = NULL
  ) +

  theme_classic(base_size = 12) +

  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    ),

    axis.line = element_blank(),

    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.55
    ),

    axis.text = element_text(
      colour = "black",
      size = 10.5
    ),

    axis.text.y = element_text(
      margin = margin(r = 5)
    ),

    axis.title = element_text(
      colour = "black",
      size = 12
    ),

    plot.title = element_text(
      face = "bold",
      size = 14.5,
      hjust = 0
    ),

    plot.subtitle = element_text(
      size = 11.5,
      hjust = 0
    ),

    plot.margin = margin(
      10,
      18,
      8,
      8
    )
  )

## ------------------------------------------------------------
## Save
## ------------------------------------------------------------

ggsave(
  file.path(
    outdir,
    "Figure7_07_chromatin_enrichment.pdf"
  ),
  p,
  width = 9.2,
  height = 4.4,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_07_chromatin_enrichment.png"
  ),
  p,
  width = 9.2,
  height = 4.4,
  dpi = 400,
  bg = "white"
)

fwrite(
  d,
  file.path(
    outdir,
    "Figure7_07_chromatin_enrichment_plot_data.tsv"
  ),
  sep = "\t"
)

cat("\n07 complete.\n")
