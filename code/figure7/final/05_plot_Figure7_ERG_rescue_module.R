#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- paste0(
  "output/figure7/source_data/",
  "Figure7_IK1_ERG_CRISPRi_ERG_rescue_integration.tsv.gz"
)

outdir <- "output/figure7/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

x <- fread(infile)

stopifnot(
  all(c(
    "gene_name",
    "IK1_class",
    "ERG_class",
    "rescue_low_log2FC",
    "rescue_high_log2FC"
  ) %in% names(x))
)

## ------------------------------------------------------------
## Define PDX2 IK1-down comparison groups dynamically
##
## ERG-dependent =
## down after PDX2 IK1 induction
## AND down after ERG CRISPRi
## ------------------------------------------------------------

x[
  ,
  module := fifelse(
    IK1_class == "Down" &
      ERG_class == "Down",
    "IK1-down + ERG-dependent",
    fifelse(
      IK1_class == "Down",
      "Other IK1-down",
      NA_character_
    )
  )
]

d <- x[
  !is.na(module)
]

cat("\n===== GROUP COUNTS =====\n")
print(d[, .N, by = module])

n_other <- d[
  module == "Other IK1-down",
  .N
]

n_ergdep <- d[
  module == "IK1-down + ERG-dependent",
  .N
]

cat(
  "\nOther IK1-down:", n_other,
  "\nIK1-down + ERG-dependent:", n_ergdep,
  "\n"
)

## ------------------------------------------------------------
## Long format
## ------------------------------------------------------------

long <- melt(
  d[
    ,
    .(
      gene_name,
      module,
      rescue_low_log2FC,
      rescue_high_log2FC
    )
  ],
  id.vars = c(
    "gene_name",
    "module"
  ),
  variable.name = "dose",
  value.name = "rescue_log2FC"
)

long[
  ,
  dose := factor(
    dose,
    levels = c(
      "rescue_low_log2FC",
      "rescue_high_log2FC"
    ),
    labels = c(
      "Low ERG rescue",
      "High ERG rescue"
    )
  )
]

group_labels <- c(
  "Other IK1-down" =
    sprintf(
      "Other IK1-down\n(n = %d)",
      n_other
    ),

  "IK1-down + ERG-dependent" =
    sprintf(
      "IK1-down + ERG-dependent\n(n = %d)",
      n_ergdep
    )
)

long[
  ,
  module := factor(
    module,
    levels = c(
      "Other IK1-down",
      "IK1-down + ERG-dependent"
    )
  )
]

## ------------------------------------------------------------
## Statistics
## ------------------------------------------------------------

stats <- long[
  ,
  {
    a <- rescue_log2FC[
      module == "IK1-down + ERG-dependent"
    ]

    b <- rescue_log2FC[
      module == "Other IK1-down"
    ]

    wt <- wilcox.test(
      a,
      b,
      alternative = "greater",
      exact = FALSE
    )

    .(
      pvalue = wt$p.value,
      median_other =
        median(b, na.rm = TRUE),
      median_ergdep =
        median(a, na.rm = TRUE)
    )
  },
  by = dose
]

stats[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

stats[
  ,
  sig_label := fifelse(
    FDR < 0.001,
    "***",
    fifelse(
      FDR < 0.01,
      "**",
      fifelse(
        FDR < 0.05,
        "*",
        "ns"
      )
    )
  )
]

cat("\n===== RESCUE STATISTICS =====\n")
print(stats)

## ------------------------------------------------------------
## Annotation heights
## ------------------------------------------------------------

yr <- range(
  long$rescue_log2FC,
  na.rm = TRUE
)

y_span <- diff(yr)

stats[
  ,
  y_bracket := max(
    long$rescue_log2FC,
    na.rm = TRUE
  ) + 0.08 * y_span
]

stats[
  ,
  y_text := y_bracket +
    0.035 * y_span
]

## ------------------------------------------------------------
## Plot aesthetic
##
## Matches existing manuscript violin convention:
## gray = reference/background
## blue = IK1-down + ERG-dependent
## solid fill, black outlines, white boxplots
## NO alpha
## ------------------------------------------------------------

fill_cols <- c(
  "Other IK1-down" = "grey70",
  "IK1-down + ERG-dependent" = "#4C78A8"
)

p <- ggplot(
  long,
  aes(
    x = module,
    y = rescue_log2FC,
    fill = module
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.45,
    colour = "black"
  ) +

  geom_violin(
    trim = TRUE,
    scale = "width",
    linewidth = 0.65,
    colour = "black"
  ) +

  geom_boxplot(
    width = 0.16,
    outlier.shape = NA,
    linewidth = 0.65,
    fill = "white",
    colour = "black"
  ) +

  ## significance bracket
  geom_segment(
    data = stats,
    aes(
      x = 1,
      xend = 2,
      y = y_bracket,
      yend = y_bracket
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    colour = "black"
  ) +

  geom_segment(
    data = stats,
    aes(
      x = 1,
      xend = 1,
      y = y_bracket,
      yend = y_bracket - 0.04 * y_span
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    colour = "black"
  ) +

  geom_segment(
    data = stats,
    aes(
      x = 2,
      xend = 2,
      y = y_bracket,
      yend = y_bracket - 0.04 * y_span
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    colour = "black"
  ) +

  geom_text(
    data = stats,
    aes(
      x = 1.5,
      y = y_text,
      label = sig_label
    ),
    inherit.aes = FALSE,
    size = 4.2,
    fontface = "bold",
    colour = "black"
  ) +

  facet_wrap(
    ~dose,
    nrow = 1
  ) +

  scale_fill_manual(
    values = fill_cols,
    guide = "none"
  ) +

  scale_x_discrete(
    labels = group_labels
  ) +

  coord_cartesian(
    ylim = c(
      yr[1],
      max(stats$y_text) +
        0.05 * y_span
    ),
    clip = "off"
  ) +

  labs(
    title =
      "ERG preferentially rescues IK1-down / ERG-dependent genes",
    x = NULL,
    y = "ERG rescue log2 fold change"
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

    axis.text.x = element_text(
      angle = 30,
      hjust = 1,
      vjust = 1
    ),

    axis.title = element_text(
      colour = "black"
    ),

    strip.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.8
    ),

    strip.text = element_text(
      face = "bold",
      colour = "black",
      size = 11
    ),

    plot.title = element_text(
      face = "bold",
      size = 14
    ),

    plot.margin = margin(
      10,
      10,
      18,
      10
    )
  )

## ------------------------------------------------------------
## Save
## ------------------------------------------------------------

ggsave(
  file.path(
    outdir,
    "Figure7_05_ERG_rescue_module.pdf"
  ),
  p,
  width = 6.6,
  height = 4.7,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_05_ERG_rescue_module.png"
  ),
  p,
  width = 6.6,
  height = 4.7,
  dpi = 400,
  bg = "white"
)

fwrite(
  stats,
  file.path(
    outdir,
    "Figure7_05_ERG_rescue_module_statistics.tsv"
  ),
  sep = "\t"
)

cat("\n05 complete.\n")
