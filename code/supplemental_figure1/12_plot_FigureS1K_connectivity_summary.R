#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

induction_file <- "output/supplemental_figure1/source_data/FigureS1E_induction_cell_line_degree.tsv"
bulk_sample_file <- "output/supplemental_figure1/source_data/FigureS1I_bulk_degree_by_sample.tsv.gz"
bulk_mean_file <- "output/supplemental_figure1/source_data/FigureS1I_bulk_WT_IK6_mean_degree.tsv"

figure_dir <- "output/supplemental_figure1/figures"
source_dir <- "output/supplemental_figure1/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  induction_file,
  bulk_sample_file,
  bulk_mean_file
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0L) {
  stop(
    "Missing input files:\n",
    paste(missing_files, collapse = "\n")
  )
}

selected_tfs <- c(
  "SPIB",
  "ERG",
  "TBX21",
  "IKZF1",
  "CEBPA",
  "ELK3"
)

induction <- fread(induction_file)

required_induction_columns <- c(
  "cell_line",
  "TF",
  "CON_degree",
  "IK1_degree"
)

missing_induction_columns <- setdiff(
  required_induction_columns,
  names(induction)
)

if (length(missing_induction_columns) > 0L) {
  stop(
    "Missing induction columns: ",
    paste(missing_induction_columns, collapse = ", ")
  )
}

induction <- induction[
  TF %in% selected_tfs,
  .(
    TF,
    cell_line,
    CON = CON_degree,
    IK1 = IK1_degree
  )
]

induction_long <- melt(
  induction,
  id.vars = c(
    "TF",
    "cell_line"
  ),
  variable.name = "condition",
  value.name = "degree"
)

induction_long[
  ,
  condition := factor(
    condition,
    levels = c(
      "CON",
      "IK1"
    ),
    labels = c(
      "Control",
      "IK1-induced"
    )
  )
]

induction_long[
  ,
  TF := factor(
    TF,
    levels = selected_tfs
  )
]

induction_mean <- induction_long[
  ,
  .(
    degree = mean(
      degree,
      na.rm = TRUE
    )
  ),
  by = .(
    TF,
    condition
  )
]

bulk_sample <- fread(bulk_sample_file)

required_bulk_sample_columns <- c(
  "sample",
  "group",
  "TF",
  "degree"
)

missing_bulk_sample_columns <- setdiff(
  required_bulk_sample_columns,
  names(bulk_sample)
)

if (length(missing_bulk_sample_columns) > 0L) {
  stop(
    "Missing bulk sample columns: ",
    paste(missing_bulk_sample_columns, collapse = ", ")
  )
}

bulk_sample <- bulk_sample[
  TF %in% selected_tfs,
  .(
    TF,
    sample,
    status = group,
    degree
  )
]

bulk_sample[
  ,
  status := factor(
    status,
    levels = c(
      "IK6",
      "WT"
    )
  )
]

bulk_sample[
  ,
  TF := factor(
    TF,
    levels = selected_tfs
  )
]

bulk_mean <- fread(bulk_mean_file)

required_bulk_mean_columns <- c(
  "TF",
  "IK6_mean",
  "WT_mean"
)

missing_bulk_mean_columns <- setdiff(
  required_bulk_mean_columns,
  names(bulk_mean)
)

if (length(missing_bulk_mean_columns) > 0L) {
  stop(
    "Missing bulk mean columns: ",
    paste(missing_bulk_mean_columns, collapse = ", ")
  )
}

bulk_mean <- bulk_mean[
  TF %in% selected_tfs,
  .(
    TF,
    IK6 = IK6_mean,
    WT = WT_mean
  )
]

bulk_mean_long <- melt(
  bulk_mean,
  id.vars = "TF",
  variable.name = "status",
  value.name = "degree"
)

bulk_mean_long[
  ,
  status := factor(
    status,
    levels = c(
      "IK6",
      "WT"
    )
  )
]

bulk_mean_long[
  ,
  TF := factor(
    TF,
    levels = selected_tfs
  )
]

induction_plot <- ggplot() +
  geom_line(
    data = induction_long,
    aes(
      x = condition,
      y = degree,
      group = cell_line
    ),
    colour = "grey70",
    linewidth = 1.2
  ) +
  geom_point(
    data = induction_long,
    aes(
      x = condition,
      y = degree
    ),
    shape = 21,
    fill = "#9ecae1",
    colour = "white",
    stroke = 0.5,
    size = 3
  ) +
  geom_line(
    data = induction_mean,
    aes(
      x = condition,
      y = degree,
      group = 1
    ),
    colour = "black",
    linewidth = 1.2
  ) +
  geom_point(
    data = induction_mean,
    aes(
      x = condition,
      y = degree
    ),
    shape = 21,
    fill = "#2f73b8",
    colour = "black",
    stroke = 1.2,
    size = 5
  ) +
  facet_grid(
    rows = vars(TF),
    scales = "free_y",
    switch = "y"
  ) +
  labs(
    title = "Induction",
    x = NULL,
    y = "Mean normalized degree"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    strip.background = element_rect(
      fill = "grey85",
      colour = "black",
      linewidth = 0.9
    ),
    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 12
    ),
    strip.placement = "outside",
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      colour = "black"
    ),
    axis.text.y = element_text(
      colour = "black"
    ),
    axis.line = element_line(
      linewidth = 0.8,
      colour = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.7,
      colour = "black"
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "plain",
      size = 15
    ),
    plot.margin = margin(
      5,
      5,
      5,
      5
    )
  )

bulk_plot <- ggplot() +
  geom_point(
    data = bulk_sample,
    aes(
      x = status,
      y = degree
    ),
    colour = "#74a7db",
    alpha = 0.55,
    size = 3,
    position = position_jitter(
      width = 0.035,
      height = 0
    )
  ) +
  geom_line(
    data = bulk_mean_long,
    aes(
      x = status,
      y = degree,
      group = 1
    ),
    colour = "black",
    linewidth = 1.2
  ) +
  geom_point(
    data = bulk_mean_long,
    aes(
      x = status,
      y = degree
    ),
    shape = 21,
    fill = "#2f73b8",
    colour = "black",
    stroke = 1.2,
    size = 5
  ) +
  facet_grid(
    rows = vars(TF),
    scales = "free_y"
  ) +
  labs(
    title = "IKAROS status",
    x = NULL,
    y = NULL
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      colour = "black"
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line.x = element_line(
      linewidth = 0.8,
      colour = "black"
    ),
    axis.ticks.x = element_line(
      linewidth = 0.7,
      colour = "black"
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "plain",
      size = 15
    ),
    plot.margin = margin(
      5,
      5,
      5,
      5
    )
  )

combined_plot <- induction_plot +
  bulk_plot +
  plot_layout(
    widths = c(
      1,
      0.9
    )
  )

pdf_file <- file.path(
  figure_dir,
  "FigureS1K_connectivity_summary.pdf"
)

png_file <- file.path(
  figure_dir,
  "FigureS1K_connectivity_summary.png"
)

ggsave(
  filename = pdf_file,
  plot = combined_plot,
  width = 7.5,
  height = 9.5,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = png_file,
  plot = combined_plot,
  width = 7.5,
  height = 9.5,
  units = "in",
  dpi = 300,
  bg = "white"
)

induction_source <- copy(induction_long)

induction_source[
  ,
  `:=`(
    comparison = "Induction",
    sample = cell_line,
    group = as.character(condition)
  )
]

induction_source <- induction_source[
  ,
  .(
    comparison,
    TF = as.character(TF),
    sample,
    group,
    degree
  )
]

bulk_source <- copy(bulk_sample)

bulk_source[
  ,
  `:=`(
    comparison = "IKAROS status",
    group = as.character(status)
  )
]

bulk_source <- bulk_source[
  ,
  .(
    comparison,
    TF = as.character(TF),
    sample,
    group,
    degree
  )
]

source_data <- rbindlist(
  list(
    induction_source,
    bulk_source
  ),
  use.names = TRUE
)

fwrite(
  source_data,
  file.path(
    source_dir,
    "FigureS1K_connectivity_summary.tsv"
  ),
  sep = "\t"
)

mean_source <- rbindlist(
  list(
    induction_mean[
      ,
      .(
        comparison = "Induction",
        TF = as.character(TF),
        group = as.character(condition),
        mean_degree = degree
      )
    ],
    bulk_mean_long[
      ,
      .(
        comparison = "IKAROS status",
        TF = as.character(TF),
        group = as.character(status),
        mean_degree = degree
      )
    ]
  ),
  use.names = TRUE
)

fwrite(
  mean_source,
  file.path(
    source_dir,
    "FigureS1K_connectivity_summary_means.tsv"
  ),
  sep = "\t"
)

cat("\nSaved:\n")
cat("  ", pdf_file, "\n", sep = "")
cat("  ", png_file, "\n", sep = "")
cat(
  "  ",
  file.path(
    source_dir,
    "FigureS1K_connectivity_summary.tsv"
  ),
  "\n",
  sep = ""
)
cat(
  "  ",
  file.path(
    source_dir,
    "FigureS1K_connectivity_summary_means.tsv"
  ),
  "\n",
  sep = ""
)
