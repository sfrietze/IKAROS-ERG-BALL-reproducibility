#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/figure6/source_data/Figure6A_H3K27ac_HiChIP_loop_class_assignments.tsv"

outdir <- "output/supplemental_figure6/final"
source_dir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

x <- fread(infile)

keep_classes <- c(
  "P-P",
  "P-E",
  "E-E",
  "S-P",
  "S-E"
)

x[
  ,
  display_class := fifelse(
    plot_class %chin% keep_classes,
    plot_class,
    "Other"
  )
]

x <- x[
  condition %chin% c("CON", "IK1")
]

summary_dt <- x[
  ,
  .N,
  by = .(
    condition,
    display_class
  )
]

summary_dt[
  ,
  total := sum(N),
  by = condition
]

summary_dt[
  ,
  percent := 100 * N / total
]

summary_dt[
  ,
  display_class := factor(
    display_class,
    levels = rev(
      c(
        "P-P",
        "P-E",
        "E-E",
        "S-P",
        "S-E",
        "Other"
      )
    )
  )
]

summary_dt[
  ,
  condition := factor(
    condition,
    levels = c(
      "CON",
      "IK1"
    )
  )
]

summary_dt[
  ,
  percent_label := sprintf(
    "%.0f%%",
    percent
  )
]

p <- ggplot(
  summary_dt,
  aes(
    x = percent,
    y = display_class
  )
) +
  geom_col(
    width = 0.68,
    fill = "grey72"
  ) +
  geom_text(
    aes(
      label = percent_label
    ),
    hjust = 1.12,
    size = 4
  ) +
  facet_grid(
    . ~ condition
  ) +
  scale_x_continuous(
    limits = c(0, 33),
    breaks = c(
      0,
      10,
      20,
      30
    ),
    expand = c(0, 0)
  ) +
  labs(
    x = "Percentage of loops (%)",
    y = "Loop class"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      size = 14
    ),
    panel.spacing.x = unit(
      0.35,
      "cm"
    ),
    axis.title.y = element_text(
      margin = margin(r = 8)
    )
  )

ggsave(
  file.path(
    outdir,
    "SFigure6G_loop_class_composition.pdf"
  ),
  p,
  width = 6.2,
  height = 4.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "SFigure6G_loop_class_composition.png"
  ),
  p,
  width = 6.2,
  height = 4.5,
  dpi = 300,
  bg = "white"
)

fwrite(
  summary_dt[
    order(
      condition,
      -percent
    )
  ],
  file.path(
    source_dir,
    "SFigure6G_loop_class_composition.tsv"
  ),
  sep = "\t"
)

cat(
  "CON loops:",
  x[condition == "CON", .N],
  "\n"
)

cat(
  "IK1 loops:",
  x[condition == "IK1", .N],
  "\n"
)

print(
  summary_dt[
    order(
      condition,
      display_class
    )
  ]
)
