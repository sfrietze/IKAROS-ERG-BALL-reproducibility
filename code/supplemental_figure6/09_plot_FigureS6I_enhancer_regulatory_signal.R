#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

## ------------------------------------------------------------
## Paths
## ------------------------------------------------------------

src <- "output/figure6/final/source_data"
out <- "output/supplemental_figure6/final"

anchor_file <- file.path(
  src,
  "Figure6D_differential_enhancer_anchor_regulatory_state.tsv"
)

dar_file <- file.path(
  src,
  "Figure6D_DAR_proportions.tsv"
)

stats_file <- file.path(
  src,
  "Figure6D_IKAROS_ERG_statistics.tsv"
)

## ------------------------------------------------------------
## Read data
## ------------------------------------------------------------

x <- fread(anchor_file)
dar <- fread(dar_file)
st <- fread(stats_file)

dar_stats <- fread(
  file.path(
    src,
    "Figure6D_DAR_enrichment_statistics.tsv"
  )
)

x <- x[anchor_direction %chin% c("Loss", "Gain")]

x[, anchor_direction :=
    factor(anchor_direction, levels = c("Loss", "Gain"))]

## Explicit plotting values.
## These columns are already the condition contrasts used in the analysis.

chip <- rbindlist(
  list(
    x[
      anchor_direction %chin% c("Loss", "Gain") &
        is.finite(IKAROS_log2delta),
      .(
        anchor_direction,
        feature = "IKAROS",
        delta = IKAROS_log2delta
      )
    ],
    x[
      anchor_direction %chin% c("Loss", "Gain") &
        is.finite(ERG_log2delta),
      .(
        anchor_direction,
        feature = "ERG",
        delta = ERG_log2delta
      )
    ]
  ),
  use.names = TRUE
)

chip[
  ,
  anchor_direction := factor(
    anchor_direction,
    levels = c(
      "Loss",
      "Gain"
    )
  )
]


cols <- c(
  "Loss" = "steelblue",
  "Gain" = "firebrick"
)

dar[
  ,
  anchor_direction := factor(
    anchor_direction,
    levels = c("Loss", "Gain")
  )
]

dar[
  ,
  DAR_state := factor(
    DAR_state,
    levels = c("Closed", "Open")
  )
]

dar[
  ,
  count_label := paste0(
    n,
    "/",
    total
  )
]

dar_stats[
  ,
  DAR_state := ATAC_state
]

dar_stats[
  ,
  fdr_label := sprintf(
    "FDR = %.1e",
    FDR
  )
]

dar_stats[
  ,
  label_y := fifelse(
    DAR_state == "Closed",
    13.2,
    6.6
  )
]

p_atac <- ggplot(
  dar,
  aes(
    x = DAR_state,
    y = percent,
    fill = anchor_direction
  )
) +
  geom_col(
    position = position_dodge(width = 0.72),
    width = 0.64,
    color = "black",
    linewidth = 0.35
  ) +
  geom_text(
    aes(
      label = count_label
    ),
    position = position_dodge(width = 0.72),
    vjust = -0.35,
    size = 3.2
  ) +
  geom_text(
    data = dar_stats,
    aes(
      x = DAR_state,
      y = label_y,
      label = fdr_label
    ),
    inherit.aes = FALSE,
    size = 3.2
  ) +
  scale_fill_manual(
    values = c(
      "Loss" = "steelblue",
      "Gain" = "firebrick"
    )
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.12)
    )
  ) +
  labs(
    title = "ATAC-seq",
    x = NULL,
    y = "Differential enhancer anchors (%)",
    fill = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "top",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 13
    )
  )


make_chip_panel <- function(feature_name) {

  z <- chip[feature == feature_name]
  ss <- st[feature == feature_name]

  ymax <- max(z$delta, na.rm = TRUE)
  ymin <- min(z$delta, na.rm = TRUE)
  yrange <- ymax - ymin

  annotation_y <- ymax + 0.08 * yrange

  ggplot(
    z,
    aes(
      x = anchor_direction,
      y = delta,
      fill = anchor_direction
    )
  ) +
    geom_violin(
      trim = TRUE,
      scale = "width",
      color = "black",
      linewidth = 0.4
    ) +
    geom_boxplot(
      width = 0.16,
      outlier.shape = NA,
      fill = "white",
      color = "black",
      linewidth = 0.4
    ) +
    geom_hline(
      yintercept = 0,
      linetype = 2,
      color = "grey50",
      linewidth = 0.5
    ) +
    scale_fill_manual(values = cols) +
    expand_limits(
      y = annotation_y + 0.05 * yrange
    ) +
    annotate(
      "text",
      x = 1.5,
      y = annotation_y,
      label = sprintf("FDR = %.1e", ss$FDR),
      size = 3.6
    ) +
    labs(
      title = paste0(feature_name, " ChIP-seq"),
      x = NULL,
      y = expression(
        Delta*" ChIP-seq signal  [log"[2]*"(IK1 / CON)]"
      )
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 13
      )
    )
}

p_ik <- make_chip_panel("IKAROS")
p_erg <- make_chip_panel("ERG")

## Remove redundant y title from third panel.
p_erg <- p_erg +
  labs(y = NULL)

## ------------------------------------------------------------
## Assemble
## ------------------------------------------------------------

fig <- p_atac + p_ik + p_erg +
  plot_layout(widths = c(1.25, 1, 1))

source_dir <- file.path(out, "source_data")
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

fwrite(
  dar,
  file.path(
    source_dir,
    "SFigure6I_ATAC_enhancer_anchor_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  chip,
  file.path(
    source_dir,
    "SFigure6I_ChIP_enhancer_anchor_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  dar_stats,
  file.path(
    source_dir,
    "SFigure6I_ATAC_enrichment_statistics.tsv"
  ),
  sep = "\t"
)

fwrite(
  st,
  file.path(
    source_dir,
    "SFigure6I_ChIP_statistics.tsv"
  ),
  sep = "\t"
)

ggsave(
  file.path(out, "SFigure6I_enhancer_regulatory_signal.pdf"),
  fig,
  width = 10.5,
  height = 4.1,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(out, "SFigure6I_enhancer_regulatory_signal.png"),
  fig,
  width = 10.5,
  height = 4.1,
  units = "in",
  dpi = 300
)

cat("\nFigure written to:\n")
cat(file.path(out, "SFigure6I_enhancer_regulatory_signal.pdf"), "\n")
