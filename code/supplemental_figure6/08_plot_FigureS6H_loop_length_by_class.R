#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

diff_file <- "data/figure6/Figure6B_HiChIP_differential_loops.rds"
class_file <- "output/figure6/source_data/Figure6A_H3K27ac_HiChIP_loop_class_assignments.tsv"

outdir <- "output/supplemental_figure6/final"
source_dir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

diff_dt <- readRDS(diff_file) |>
  as.data.table()

diff_dt[
  ,
  loop_idx := .I
]

diff_dt[
  ,
  `:=`(
    loop_length_kb = abs(start2 - start1) / 1000,
    direction = fifelse(logFC < 0, "Loss", "Gain")
  )
]

diff_dt <- diff_dt[
  FDR < 0.05
]

class_dt <- fread(class_file)

if (!"plot_class" %in% names(class_dt)) {
  stop("plot_class column not found in class assignment file")
}

if ("loop_idx" %in% names(class_dt)) {
  plot_dt <- merge(
    diff_dt,
    unique(class_dt[, .(loop_idx, loop_class = plot_class)]),
    by = "loop_idx"
  )
} else if (
  all(
    c(
      "chr1", "start1", "end1",
      "chr2", "start2", "end2"
    ) %in% names(class_dt)
  )
) {
  plot_dt <- merge(
    diff_dt,
    unique(
      class_dt[
        ,
        .(
          chr1,
          start1,
          end1,
          chr2,
          start2,
          end2,
          loop_class = plot_class
        )
      ]
    ),
    by = c(
      "chr1",
      "start1",
      "end1",
      "chr2",
      "start2",
      "end2"
    )
  )
} else {
  stop(
    "Class assignment table must contain loop_idx or loop coordinates"
  )
}

class_levels <- c(
  "P-P",
  "P-E",
  "E-E",
  "S-P",
  "S-E",
  "Other"
)

plot_dt <- plot_dt[
  loop_class %chin% class_levels
]

plot_dt[
  ,
  loop_class := factor(
    loop_class,
    levels = class_levels
  )
]

plot_dt[
  ,
  direction := factor(
    direction,
    levels = c(
      "Loss",
      "Gain"
    )
  )
]

plot_dt <- plot_dt[
  is.finite(loop_length_kb) &
    loop_length_kb >= 50
]

cat("Loops after >=50 kb filter:", nrow(plot_dt), "\n")

stat_dt <- plot_dt[
  ,
  {
    x <- loop_length_kb[
      direction == "Loss"
    ]

    y <- loop_length_kb[
      direction == "Gain"
    ]

    pval <- if (
      length(x) > 0 &&
      length(y) > 0
    ) {
      wilcox.test(
        x,
        y,
        exact = FALSE
      )$p.value
    } else {
      NA_real_
    }

    .(
      loss_n = length(x),
      gain_n = length(y),
      loss_median_kb = if (length(x)) median(x) else NA_real_,
      gain_median_kb = if (length(y)) median(y) else NA_real_,
      delta_median_kb = if (
        length(x) &&
        length(y)
      ) {
        median(x) - median(y)
      } else {
        NA_real_
      },
      pvalue = pval
    )
  },
  by = loop_class
]

stat_dt[
  ,
  FDR := NA_real_
]

stat_dt[
  !is.na(pvalue),
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

stat_dt[
  ,
  significance := fifelse(
    FDR < 0.001,
    "***",
    fifelse(
      FDR < 0.01,
      "**",
      fifelse(
        FDR < 0.05,
        "*",
        ""
      )
    )
  )
]

stat_dt[
  ,
  label_y := 235
]

p <- ggplot(
  plot_dt,
  aes(
    x = loop_class,
    y = loop_length_kb,
    fill = direction
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    linewidth = 0.35,
    width = 0.68,
    position = position_dodge(
      width = 0.72
    )
  ) +
  coord_cartesian(
    ylim = c(
      0,
      200
    )
  ) +
  scale_fill_manual(
    values = c(
      "Loss" = "steelblue",
      "Gain" = "firebrick"
    )
  ) +
  labs(
    x = "Loop class",
    y = "Loop length (kb)",
    fill = NULL
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    legend.position = "top"
  )

ggsave(
  file.path(
    outdir,
    "SFigure6H_loop_length_by_class.pdf"
  ),
  p,
  width = 7,
  height = 4.5,
  device = cairo_pdf
)

fwrite(
  plot_dt[
    ,
    .(
      loop_idx,
      loop_class,
      direction,
      loop_length_kb,
      logFC,
      PValue,
      FDR
    )
  ],
  file.path(
    source_dir,
    "SFigure6H_loop_length_by_class_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  stat_dt,
  file.path(
    source_dir,
    "SFigure6H_loop_length_by_class_statistics.tsv"
  ),
  sep = "\t"
)

cat(
  "Loops plotted:",
  nrow(plot_dt),
  "\n"
)

print(stat_dt)
