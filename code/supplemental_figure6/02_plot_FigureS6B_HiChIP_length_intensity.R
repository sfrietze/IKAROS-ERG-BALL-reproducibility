#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

infile <- "data/figure6/Figure6B_HiChIP_differential_loops.rds"

outdir <- "output/supplemental_figure6/final"
source_dir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

x <- as.data.table(readRDS(infile))

required <- c(
  "start1",
  "start2",
  "PValue",
  "logFC",
  "CTRL_rep1_RawCC",
  "CTRL_rep2_RawCC",
  "IK1_rep1_RawCC",
  "IK1_rep2_RawCC"
)

if (!all(required %in% names(x))) {
  stop(
    "Missing columns: ",
    paste(setdiff(required, names(x)), collapse = ", ")
  )
}

all_dt <- copy(x)

all_dt[
  ,
  `:=`(
    length_kb = abs(start2 - start1) / 1000,
    intensity_CON = log10(
      pmax(
        CTRL_rep1_RawCC,
        CTRL_rep2_RawCC,
        na.rm = TRUE
      ) + 1
    ),
    intensity_IK1 = log10(
      pmax(
        IK1_rep1_RawCC,
        IK1_rep2_RawCC,
        na.rm = TRUE
      ) + 1
    )
  )
]

all_loops_long <- rbindlist(
  list(
    all_dt[
      ,
      .(
        length_kb,
        intensity = intensity_CON,
        group = "CON"
      )
    ],
    all_dt[
      ,
      .(
        length_kb,
        intensity = intensity_IK1,
        group = "IK1"
      )
    ]
  )
)

all_loops_long[
  ,
  group := factor(
    group,
    levels = c("CON", "IK1")
  )
]

density_colors <- c(
  "#fff5f0",
  "#fcbba1",
  "#fc9272",
  "#de2d26",
  "#a50f15"
)

p_all <- ggplot(
  all_loops_long,
  aes(
    x = length_kb,
    y = intensity
  )
) +
  stat_density_2d(
    aes(
      fill = after_stat(level)
    ),
    geom = "polygon",
    contour_var = "density",
    bins = 15
  ) +
  scale_fill_gradientn(
    colors = density_colors,
    name = "Density Level"
  ) +
  facet_wrap(
    ~group,
    ncol = 1
  ) +
  coord_cartesian(
    xlim = c(50, 800),
    ylim = c(0.9, 3),
    expand = FALSE
  ) +
  labs(
    x = "loop length (Kb)",
    y = "log10 HiChIP intensity"
  ) +
  theme_gray(
    base_size = 12
  ) +
  theme(
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.5
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      size = 13
    ),
    legend.position = c(0.77, 0.84),
    legend.background = element_rect(
      fill = "white",
      color = NA
    )
  )

diff_dt <- copy(x)[
  PValue < 0.01 &
    abs(start2 - start1) >= 5e4
]

diff_dt[
  ,
  `:=`(
    length_kb = abs(start2 - start1) / 1000,
    intensity = log10(
      pmax(
        IK1_rep1_RawCC,
        IK1_rep2_RawCC,
        CTRL_rep1_RawCC,
        CTRL_rep2_RawCC,
        na.rm = TRUE
      ) + 1
    ),
    group = fifelse(
      logFC > 0,
      "Up",
      "Down"
    )
  )
]

diff_dt[
  ,
  group := factor(
    group,
    levels = c("Down", "Up")
  )
]

p_diff <- ggplot(
  diff_dt,
  aes(
    x = length_kb,
    y = intensity
  )
) +
  stat_density_2d(
    aes(
      fill = after_stat(level)
    ),
    geom = "polygon",
    contour_var = "density",
    bins = 15
  ) +
  scale_fill_gradientn(
    colors = density_colors,
    name = "Density Level"
  ) +
  facet_wrap(
    ~group,
    ncol = 1
  ) +
  coord_cartesian(
    xlim = c(50, 200),
    ylim = c(0.9, 3),
    expand = FALSE
  ) +
  labs(
    x = "loop length (Kb)",
    y = "log10 HiChIP intensity"
  ) +
  theme_gray(
    base_size = 12
  ) +
  theme(
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.5
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      size = 13
    ),
    legend.position = c(0.77, 0.84),
    legend.background = element_rect(
      fill = "white",
      color = NA
    )
  )

fig <- p_all + p_diff +
  plot_layout(
    ncol = 2,
    widths = c(1, 1)
  )

ggsave(
  file.path(
    outdir,
    "SFigure6B_HiChIP_length_intensity.pdf"
  ),
  fig,
  width = 8.4,
  height = 5.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "SFigure6B_HiChIP_length_intensity.png"
  ),
  fig,
  width = 8.4,
  height = 5.5,
  dpi = 300,
  bg = "white"
)

fwrite(
  all_loops_long,
  file.path(
    source_dir,
    "SFigure6B_all_loops_length_intensity.tsv"
  ),
  sep = "\t"
)

fwrite(
  diff_dt[
    ,
    .(
      chr1,
      start1,
      end1,
      chr2,
      start2,
      end2,
      length_kb,
      intensity,
      logFC,
      PValue,
      FDR,
      group
    )
  ],
  file.path(
    source_dir,
    "SFigure6B_differential_loops_length_intensity.tsv"
  ),
  sep = "\t"
)

cat("All loops:", nrow(all_dt), "\n")
cat("Differential loops:", nrow(diff_dt), "\n")
print(diff_dt[, .N, by = group])
