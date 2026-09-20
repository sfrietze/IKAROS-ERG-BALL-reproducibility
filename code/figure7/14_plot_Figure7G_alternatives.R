suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

infile <- "output/figure7/source_data/Figure7_differential_regions_regulatory_annotation.tsv"
outdir <- "output/figure7"

x <- fread(infile)

x <- x[
  direction_class %in% c("Loss", "Gain", "Mixed")
]

x[
  ,
  label := NA_character_
]

label_genes <- c(
  "ETV6",
  "IL7R",
  "ITGA6",
  "CCDC26",
  "GJB2",
  "IKZF1",
  "HRH2",
  "MRC1",
  "ETS1",
  "CORO2A",
  "CD44"
)

for (g in label_genes) {
  ii <- which(
    !is.na(x$genes_inside) &
      grepl(
        paste0("(^|,)", g, "(,|$)"),
        x$genes_inside
      )
  )

  if (length(ii) > 0L) {
    ii <- ii[order(x$rank[ii])]
    x[ii[1], label := g]
  }
}

x[
  ,
  enhancer_match := fifelse(
    direction_class == "Loss",
    frac_H3K27ac_down,
    fifelse(
      direction_class == "Gain",
      frac_H3K27ac_up,
      pmax(
        frac_H3K27ac_down,
        frac_H3K27ac_up,
        na.rm = TRUE
      )
    )
  )
]

p1 <- ggplot(
  x[
    n_loops >= 3
  ],
  aes(
    x = enhancer_match,
    y = n_loops,
    fill = direction_class
  )
) +
  geom_point(
    shape = 21,
    size = 3.6,
    stroke = 0.6,
    color = "grey35",
    alpha = 0.85
  ) +
  geom_text_repel(
    data = x[
      n_loops >= 3 &
        !is.na(label)
    ],
    aes(label = label),
    color = "black",
    size = 3.0,
    min.segment.length = 0,
    segment.color = "grey40",
    max.overlaps = Inf,
    seed = 1,
    show.legend = FALSE
  ) +
  scale_fill_manual(
    values = c(
      Loss = "#377EB8",
      Mixed = "gray60",
      Gain = "#E41A1C"
    )
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  labs(
    x = "Fraction of anchors with concordant H3K27ac change",
    y = "Significant loops",
    fill = NULL
  ) +
  theme_classic(base_size = 11)

top <- copy(
  x[
    order(-n_loops, min_FDR)
  ][
    1:20
  ]
)

top[
  ,
  display_label := fifelse(
    !is.na(label),
    label,
    paste0(
      chr,
      ":",
      round(domain_start / 1e6, 2),
      "-",
      round(domain_end / 1e6, 2),
      " Mb"
    )
  )
]

top[
  ,
  display_label := factor(
    display_label,
    levels = rev(display_label)
  )
]

p2a <- ggplot(
  top,
  aes(
    x = n_loops,
    y = display_label,
    fill = direction_class
  )
) +
  geom_col(
    width = 0.7
  ) +
  scale_fill_manual(
    values = c(
      Loss = "#377EB8",
      Mixed = "gray60",
      Gain = "#E41A1C"
    )
  ) +
  labs(
    x = "Significant loops",
    y = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none"
  )

ann <- rbindlist(
  list(
    top[
      ,
      .(
        display_label,
        feature = "H3K27ac down",
        value = frac_H3K27ac_down
      )
    ],
    top[
      ,
      .(
        display_label,
        feature = "H3K27ac up",
        value = frac_H3K27ac_up
      )
    ],
    top[
      ,
      .(
        display_label,
        feature = "IKAROS",
        value = frac_IKAROS
      )
    ],
    top[
      ,
      .(
        display_label,
        feature = "ERG",
        value = frac_ERG
      )
    ]
  )
)

ann[
  ,
  feature := factor(
    feature,
    levels = c(
      "H3K27ac down",
      "H3K27ac up",
      "IKAROS",
      "ERG"
    )
  )
]

ann[
  ,
  display_label := factor(
    display_label,
    levels = levels(top$display_label)
  )
]

p2b <- ggplot(
  ann,
  aes(
    x = feature,
    y = display_label,
    fill = value
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.4
  ) +
  scale_fill_gradient(
    low = "white",
    high = "black",
    limits = c(0, 1),
    breaks = c(
      0,
      0.25,
      0.5,
      0.75,
      1
    )
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Fraction of\nanchors"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

p2 <- p2a + p2b +
  plot_layout(
    widths = c(1.8, 1)
  )

ggsave(
  file.path(
    outdir,
    "Figure7G_alt_enhancer_concordance.pdf"
  ),
  p1,
  width = 5.4,
  height = 4.3,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7G_alt_top_domains_annotation.pdf"
  ),
  p2,
  width = 8.0,
  height = 6.0,
  device = cairo_pdf
)

cat("Written:\n")
cat(
  "output/figure7/Figure7G_alt_enhancer_concordance.pdf\n"
)
cat(
  "output/figure7/Figure7G_alt_top_domains_annotation.pdf\n"
)
