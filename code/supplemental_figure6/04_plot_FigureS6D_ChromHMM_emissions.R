#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(cowplot)
  library(IKdata)
})

project_dir <- normalizePath(".", mustWork = TRUE)

anno_file <- file.path(
  project_dir,
  "data",
  "supplemental_figure6_histone",
  "chromHMM",
  "chromHMM_state_annotation_SF.csv"
)

outdir <- file.path(
  project_dir,
  "output",
  "supplemental_figure6_histone"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

theme_set(ggpubr::theme_pubr())

theme_update(
  axis.text = element_text(size = 8),
  axis.title = element_text(size = 8),
  legend.text = element_text(size = 6),
  legend.title = element_text(size = 8),
  legend.position = "bottom",
  strip.text = element_text(size = 8),
  title = element_text(size = 10),
  axis.text.x = element_text(
    angle = 45,
    hjust = 1,
    vjust = 1
  ),
  panel.background = element_blank(),
  panel.grid = element_blank(),
  axis.line = element_blank()
)

model_df <- suppressMessages(
  IKdata::chip.load_chromHMM_emissions()
) |>
  as.data.table()

model_df$state <- factor(
  model_df$state,
  levels = rev(levels(model_df$state))
)

model_df$mark <- factor(
  model_df$mark,
  levels = rev(levels(model_df$mark))
)

anno_dt <- fread(anno_file)

col_dt <- anno_dt[
  ,
  .(
    chromHMM_state = query_name,
    hex_col
  )
]

state_color_df <- unique(
  model_df[
    ,
    .(
      state,
      state_category,
      color,
      chromHMM_state
    )
  ]
)

state_color_df <- merge(
  state_color_df,
  col_dt,
  by = "chromHMM_state"
)

tmp <- unique(
  state_color_df[
    ,
    .(
      state_category,
      hex_col
    )
  ]
)

tmp <- tmp[
  order(state_category)
]

tmp[, i := seq_len(.N)]

tmp <- tmp[
  !i %in% c(2, 4, 13)
]

tmp[, i := seq_len(.N)]

tmp[state_category == "CTCF", hex_col := "purple"]
tmp[state_category == "ZNF/Rpts", hex_col := "#bebada"]
tmp[state_category == "Het", hex_col := "#8A91D0"]
tmp[state_category == "ReprPC", hex_col := "#808080"]

state_color_df[, hex_col := NULL]

state_color_df <- merge(
  state_color_df,
  tmp[
    ,
    .(
      state_category,
      hex_col
    )
  ],
  by = "state_category"
)

p_state_colors <- ggplot(
  state_color_df,
  aes(
    x = 1,
    y = state,
    fill = hex_col
  )
) +
  geom_tile() +
  scale_fill_identity() +
  theme(
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(hjust = 0)
  ) +
  labs(
    x = "",
    y = ""
  )

p_model <- ggplot(
  model_df,
  aes(
    x = mark,
    y = state,
    fill = prob
  )
) +
  geom_tile() +
  scale_fill_gradientn(
    colors = c(
      "white",
      "#6767ff"
    )
  ) +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank()
  ) +
  labs(
    fill = "Emission Probability",
    y = "",
    x = ""
  )

p <- cowplot::plot_grid(
  p_state_colors,
  p_model,
  nrow = 1,
  rel_widths = c(
    3.5,
    7
  ),
  align = "h",
  axis = "tb"
)

ggsave(
  file.path(
    outdir,
    "FigureS6D_ChromHMM_emission_probabilities.pdf"
  ),
  p,
  width = 3.95,
  height = 5.2
)

fwrite(
  model_df,
  file.path(
    source_dir,
    "FigureS6D_ChromHMM_emission_probabilities.tsv"
  ),
  sep = "\t"
)

fwrite(
  state_color_df,
  file.path(
    source_dir,
    "FigureS6D_ChromHMM_state_colors.tsv"
  ),
  sep = "\t"
)

message(
  "Figure written to: ",
  file.path(
    outdir,
    "FigureS6D_ChromHMM_emission_probabilities.pdf"
  )
)
