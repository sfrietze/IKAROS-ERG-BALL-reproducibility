#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

src <- "output/figure7/final/source_data"
out <- "output/figure7/final"

cols <- c(
  Loss = "#377EB8",
  Gain = "#E41A1C"
)

dar <- fread(
  file.path(
    src,
    "Figure7D_DAR_proportions.tsv"
  )
)

dar_stats <- fread(
  file.path(
    src,
    "Figure7D_DAR_enrichment_statistics.tsv"
  )
)

tf <- fread(
  file.path(
    src,
    "Figure7D_TF_peak_state_summary.tsv"
  )
)

tf_stats <- fread(
  file.path(
    src,
    "Figure7D_TF_peak_state_statistics.tsv"
  )
)

dar <- dar[
  DAR_state %chin% c(
    "Closed",
    "Open"
  )
]

dar[
  ,
  `:=`(
    assay = "ATAC-seq",
    state = DAR_state
  )
]

dar_plot <- dar[
  ,
  .(
    assay,
    state,
    anchor_direction,
    n,
    total,
    percent
  )
]

tf_plot <- tf[
  state %chin% c(
    "CON-specific",
    "Shared",
    "IK1-specific"
  ),
  .(
    assay = paste0(
      TF,
      " ChIP-seq"
    ),
    state,
    anchor_direction,
    n = N,
    total,
    percent
  )
]

plot_dt <- rbind(
  dar_plot,
  tf_plot,
  fill = TRUE
)

plot_dt[
  ,
  anchor_direction := factor(
    anchor_direction,
    levels = c(
      "Loss",
      "Gain"
    )
  )
]

plot_dt[
  ,
  assay := factor(
    assay,
    levels = c(
      "ATAC-seq",
      "IKAROS ChIP-seq",
      "ERG ChIP-seq"
    )
  )
]

plot_dt[
  ,
  label := sprintf(
    "%.1f%%",
    percent
  )
]

dar_stat_plot <- dar_stats[
  ,
  .(
    assay = "ATAC-seq",
    state = ATAC_state,
    FDR
  )
]

tf_stat_plot <- tf_stats[
  ,
  .(
    assay = paste0(
      TF,
      " ChIP-seq"
    ),
    state,
    FDR
  )
]

stat_dt <- rbind(
  dar_stat_plot,
  tf_stat_plot,
  fill = TRUE
)

stat_dt[
  ,
  stat_label := fifelse(
    assay == "ATAC-seq",
    fifelse(
      FDR < 0.001,
      sprintf(
        "FDR %.1e",
        FDR
      ),
      sprintf(
        "FDR %.3f",
        FDR
      )
    ),
    fifelse(
      state == "CON-specific",
      sprintf(
        "FDR %.1e",
        FDR
      ),
      "ns"
    )
  )
]

make_panel <- function(
  assay_name,
  state_levels,
  show_y = TRUE
) {

  z <- plot_dt[
    assay == assay_name &
    state %chin% state_levels
  ]

  z[
    ,
    state := factor(
      state,
      levels = state_levels
    )
  ]

  ss <- stat_dt[
    assay == assay_name &
    state %chin% state_levels
  ]

  ss[
    ,
    state := factor(
      state,
      levels = state_levels
    )
  ]

  ymax_dt <- z[
    ,
    .(
      ymax = max(
        percent,
        na.rm = TRUE
      )
    ),
    by = state
  ]

  ss[
    ymax_dt,
    on = "state",
    y := i.ymax + 2.1
  ]

  panel_ymax <- max(
    c(
      z$percent,
      ss$y
    ),
    na.rm = TRUE
  ) * 1.12

  p <- ggplot(
    z,
    aes(
      x = state,
      y = percent,
      fill = anchor_direction
    )
  ) +
    geom_col(
      position = position_dodge(
        width = 0.72
      ),
      width = 0.62,
      color = "black",
      linewidth = 0.35
    ) +
    geom_text(
      aes(
        label = label
      ),
      position = position_dodge(
        width = 0.72
      ),
      vjust = -0.35,
      size = 3.1
    ) +
    geom_text(
      data = ss,
      aes(
        x = state,
        y = y,
        label = stat_label
      ),
      inherit.aes = FALSE,
      size = 2.9
    ) +
    scale_fill_manual(
      values = cols,
      name = NULL
    ) +
    scale_y_continuous(
      limits = c(
        0,
        panel_ymax
      ),
      expand = expansion(
        mult = c(
          0,
          0
        )
      )
    ) +
    labs(
      title = assay_name,
      x = NULL,
      y = if (show_y) {
        "Enhancer anchors (%)"
      } else {
        NULL
      }
    ) +
    theme_classic(
      base_size = 11
    ) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      legend.position = "none",
      axis.text = element_text(
        color = "black"
      ),
      axis.text.x = element_text(
        angle = 0,
        hjust = 0.5
      )
    )

  p
}

p_atac <- make_panel(
  "ATAC-seq",
  c(
    "Closed",
    "Open"
  ),
  TRUE
)

p_ikaros <- make_panel(
  "IKAROS ChIP-seq",
  c(
    "CON-specific",
    "Shared",
    "IK1-specific"
  ),
  FALSE
)

p_erg <- make_panel(
  "ERG ChIP-seq",
  c(
    "CON-specific",
    "Shared",
    "IK1-specific"
  ),
  FALSE
)

legend_plot <- ggplot(
  data.table(
    x = factor(
      c(
        "Loss",
        "Gain"
      ),
      levels = c(
        "Loss",
        "Gain"
      )
    ),
    y = 1
  ),
  aes(
    x = x,
    y = y,
    fill = x
  )
) +
  geom_col() +
  scale_fill_manual(
    values = cols,
    name = NULL
  ) +
  guides(
    fill = guide_legend(
      direction = "horizontal"
    )
  ) +
  theme_void() +
  theme(
    legend.position = "top"
  )

legend <- wrap_elements(
  full = cowplot::get_legend(
    legend_plot
  )
)

body <- p_atac + p_ikaros + p_erg +
  plot_layout(
    widths = c(
      0.9,
      1.15,
      1.15
    )
  )

fig <- legend / body +
  plot_layout(
    heights = c(
      0.12,
      1
    )
  )

ggsave(
  file.path(
    out,
    "Figure7D_regulatory_state_grouped_v2.pdf"
  ),
  fig,
  width = 10.2,
  height = 4.4,
  device = cairo_pdf
)

ggsave(
  file.path(
    out,
    "Figure7D_regulatory_state_grouped_v2.png"
  ),
  fig,
  width = 10.2,
  height = 4.4,
  dpi = 300
)

fwrite(
  plot_dt,
  file.path(
    src,
    "Figure7D_regulatory_state_grouped_v2_source.tsv"
  ),
  sep = "\t"
)

cat(
  "Figure: ",
  file.path(
    out,
    "Figure7D_regulatory_state_grouped_v2.pdf"
  ),
  "\n",
  sep = ""
)
