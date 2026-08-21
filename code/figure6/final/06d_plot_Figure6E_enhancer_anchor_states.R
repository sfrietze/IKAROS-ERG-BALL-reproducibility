#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# Inputs

atac_file <- paste0(
  "output/figure6/final/source_data/",
  "Figure6D_DAR_enrichment_statistics.tsv"
)

tf_summary_file <- paste0(
  "output/figure6/final/source_data/",
  "Figure6D_TF_peak_state_summary.tsv"
)

tf_stats_file <- paste0(
  "output/figure6/final/source_data/",
  "Figure6D_TF_peak_state_statistics.tsv"
)

stopifnot(
  file.exists(atac_file),
  file.exists(tf_summary_file),
  file.exists(tf_stats_file)
)

outdir <- "output/figure6/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Existing Figure 6 colors
LOSS_COL <- "#2C7FB8"
GAIN_COL <- "#D7301F"

# Helpers

sig_label <- function(fdr) {
  fifelse(
    is.na(fdr), "",
    fifelse(
      fdr < 0.001, "***",
      fifelse(
        fdr < 0.01, "**",
        fifelse(
          fdr < 0.05, "*",
          "ns"
        )
      )
    )
  )
}

base_theme <- theme_classic(base_size = 9) +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5,
      size = 8
    ),
    axis.title.y = element_text(size = 9),
    axis.text.y = element_text(size = 8),
    plot.title = element_text(
      hjust = 0.5,
      face = "plain",
      size = 10
    ),
    legend.position = "none",
    plot.margin = margin(4, 4, 4, 4)
  )

# ATAC

atac <- fread(atac_file)

atac_long <- rbindlist(list(
  atac[
    ,
    .(
      state = ATAC_state,
      direction = "Loss",
      percent = loss_percent,
      FDR
    )
  ],
  atac[
    ,
    .(
      state = ATAC_state,
      direction = "Gain",
      percent = gain_percent,
      FDR
    )
  ]
))

atac_long[
  ,
  state := factor(
    state,
    levels = c("Closed", "Open")
  )
]

atac_long[
  ,
  direction := factor(
    direction,
    levels = c("Loss", "Gain")
  )
]

atac_ann <- unique(
  atac_long[
    ,
    .(
      state,
      FDR,
      sig = sig_label(FDR)
    )
  ]
)

atac_max <- atac_long[
  ,
  .(y = max(percent) + 1.4),
  by = state
]

atac_ann <- merge(
  atac_ann,
  atac_max,
  by = "state"
)

p_atac <- ggplot(
  atac_long,
  aes(
    x = state,
    y = percent,
    fill = direction
  )
) +
  geom_col(
    position = position_dodge(width = 0.72),
    width = 0.62,
    color = "black",
    linewidth = 0.25
  ) +
  geom_text(
    aes(label = sprintf("%.1f%%", percent)),
    position = position_dodge(width = 0.72),
    vjust = -0.35,
    size = 2.5
  ) +
  geom_text(
    data = atac_ann,
    aes(
      x = state,
      y = y,
      label = sig
    ),
    inherit.aes = FALSE,
    size = 3
  ) +
  scale_fill_manual(
    values = c(
      Loss = LOSS_COL,
      Gain = GAIN_COL
    )
  ) +
  scale_y_continuous(
    limits = c(0, 15.5),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "ATAC-seq",
    y = "Enhancer anchors (%)"
  ) +
  base_theme

# TF panels

tf_summary <- fread(tf_summary_file)
tf_stats <- fread(tf_stats_file)

# Replace malformed appended CTCF rows in combined summary
# with the dedicated CTCF summary, which retains Loss/Gain direction.
ctcf_summary_file <- paste0(
  "output/figure6/final/source_data/",
  "Figure6D_CTCF_peak_state_summary.tsv"
)

ctcf_summary <- fread(ctcf_summary_file)

# Match combined-table column name.
setnames(
  ctcf_summary,
  "direction",
  "anchor_direction"
)

tf_summary <- rbind(
  tf_summary[TF != "CTCF"],
  ctcf_summary,
  fill = TRUE
)

make_tf_panel <- function(tf_name, ymax) {

  d <- copy(tf_summary[
    TF == tf_name &
      state %chin% c(
        "CON-specific",
        "Shared",
        "IK1-specific"
      )
  ])

  if ("anchor_direction" %in% names(d)) {
    setnames(
      d,
      "anchor_direction",
      "direction"
    )
  }

  d[
    ,
    state := factor(
      state,
      levels = c(
        "CON-specific",
        "Shared",
        "IK1-specific"
      )
    )
  ]

  d[
    ,
    direction := factor(
      direction,
      levels = c(
        "Loss",
        "Gain"
      )
    )
  ]

  # Explicit x positions keep Loss/Gain bars and labels separate.
  d[, xbase := as.numeric(state)]

  d[
    ,
    xpos := xbase +
      fifelse(
        direction == "Loss",
        -0.18,
        0.18
      )
  ]

  st <- copy(tf_stats[
    TF == tf_name &
      state %chin% c(
        "CON-specific",
        "Shared",
        "IK1-specific"
      )
  ])

  st[
    ,
    state := factor(
      state,
      levels = c(
        "CON-specific",
        "Shared",
        "IK1-specific"
      )
    )
  ]

  st[, xpos := as.numeric(state)]
  st[, sig := sig_label(FDR)]

  pair_max <- d[
    ,
    .(
      pair_max = max(
        percent,
        na.rm = TRUE
      )
    ),
    by = state
  ]

  st <- merge(
    st,
    pair_max,
    by = "state",
    all.x = TRUE
  )

  # One significance label centered above each bar pair.
  st[, sig_y := pair_max + 1.8]

  ggplot(d) +

    geom_col(
      aes(
        x = xpos,
        y = percent,
        fill = direction
      ),
      width = 0.34,
      color = "black",
      linewidth = 0.25
    ) +

    geom_text(
      aes(
        x = xpos,
        y = percent + 0.45,
        label = sprintf(
          "%.1f%%",
          percent
        )
      ),
      size = 2.5
    ) +

    geom_text(
      data = st,
      aes(
        x = xpos,
        y = sig_y,
        label = sig
      ),
      inherit.aes = FALSE,
      size = 3
    ) +

    scale_fill_manual(
      values = c(
        Loss = LOSS_COL,
        Gain = GAIN_COL
      ),
      drop = FALSE
    ) +

    scale_x_continuous(
      breaks = 1:3,
      labels = c(
        "CON-specific",
        "Shared",
        "IK1-specific"
      )
    ) +

    scale_y_continuous(
      limits = c(
        0,
        ymax
      ),
      expand = expansion(
        mult = c(
          0,
          0
        )
      )
    ) +

    labs(
      title = paste0(
        tf_name,
        " ChIP-seq"
      ),
      y = NULL
    ) +

    base_theme +

    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        size = 7.5
      )
    )
}

p_ik  <- make_tf_panel("IKAROS", 24)
p_erg <- make_tf_panel("ERG", 16)
p_ctcf <- make_tf_panel("CTCF", 24)

# Assemble

p <- p_atac + p_ik + p_erg + p_ctcf +
  plot_layout(
    nrow = 1,
    widths = c(0.85, 1, 1, 1)
  )

ggsave(
  file.path(
    outdir,
    "Figure6E_enhancer_anchor_states.pdf"
  ),
  p,
  width = 8.0,
  height = 2.55,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure6E_enhancer_anchor_states.png"
  ),
  p,
  width = 8.0,
  height = 2.55,
  units = "in",
  dpi = 300
)

cat("\nWrote:\n")
cat("  Figure6E_enhancer_anchor_states.pdf\n")
cat("  Figure6E_enhancer_anchor_states.png\n")
