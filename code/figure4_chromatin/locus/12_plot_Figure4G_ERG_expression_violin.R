#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

input_file <- "data/figure4_chromatin/expression/ERG_expression_by_cell.tsv"
output_dir <- "output/figure4_chromatin/locus"
source_dir <- "output/figure4_chromatin/source_data"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

dat <- fread(input_file)

cell_column <- intersect(
  c("cell_type", "celltype", "CellType", "cluster", "group"),
  names(dat)
)[1]

expression_column <- intersect(
  c(
    "ERG",
    "erg",
    "ERG_expression",
    "expression",
    "normalized_expression",
    "value"
  ),
  names(dat)
)[1]

if (is.na(cell_column)) {
  stop(
    "Could not identify cell-type column. Columns: ",
    paste(names(dat), collapse = ", ")
  )
}

if (is.na(expression_column)) {
  numeric_columns <- names(dat)[
    vapply(dat, is.numeric, logical(1))
  ]

  if (length(numeric_columns) != 1L) {
    stop(
      "Could not identify ERG-expression column. Columns: ",
      paste(names(dat), collapse = ", ")
    )
  }

  expression_column <- numeric_columns
}

plot_dt <- dat[, .(
  cell_type = as.character(get(cell_column)),
  ERG_expression = as.numeric(get(expression_column))
)]

plot_dt[, cell_type := trimws(cell_type)]
plot_dt[, cell_type := gsub("_", " ", cell_type)]

plot_dt[
  cell_type %chin% c("ProB", "Pro B", "Pro-B"),
  cell_type := "Pro B"
]

plot_dt[
  cell_type %chin% c(
    "Pre Bl",
    "Pre B large",
    "Pre-B large",
    "Pre-B L",
    "Pre BL"
  ),
  cell_type := "Pre Bl"
]

plot_dt[
  cell_type %chin% c(
    "Pre Bs",
    "Pre B small",
    "Pre-B small",
    "Pre-B S",
    "Pre BS"
  ),
  cell_type := "Pre Bs"
]

plot_dt[
  cell_type %chin% c(
    "Immature B",
    "ImmatureB",
    "Imm. B"
  ),
  cell_type := "Immature B"
]

cell_order <- c(
  "HSC",
  "CLP",
  "Pro B",
  "Pre Bl",
  "Pre Bs",
  "Immature B"
)

cell_labels <- c(
  "HSC" = "HSC",
  "CLP" = "CLP",
  "Pro B" = "Pro-B",
  "Pre Bl" = "Pre-B large",
  "Pre Bs" = "Pre-B small",
  "Immature B" = "Immature B"
)

plot_dt <- plot_dt[
  cell_type %chin% cell_order &
    is.finite(ERG_expression)
]

if (!nrow(plot_dt)) {
  stop("No usable ERG-expression observations after filtering.")
}

plot_dt[, cell_type := factor(
  cell_type,
  levels = rev(cell_order)
)]

cell_colors <- c(
  "HSC" = "#B8E0B0",
  "CLP" = "#55C0DF",
  "Pro B" = "#9ED9E9",
  "Pre Bl" = "#282A86",
  "Pre Bs" = "#9A8FC7",
  "Immature B" = "#7A1F72"
)

set.seed(3810)

p <- ggplot(
  plot_dt,
  aes(
    x = ERG_expression,
    y = cell_type,
    fill = cell_type
  )
) +
  geom_violin(
    scale = "width",
    trim = TRUE,
    width = 0.82,
    linewidth = 0,
    alpha = 0.68
  ) +
  geom_boxplot(
    width = 0.13,
    outlier.shape = NA,
    linewidth = 0.25,
    fill = "black",
    color = "black"
  ) +
  geom_jitter(
    width = 0,
    height = 0.10,
    size = 0.22,
    alpha = 1,
    color = "black"
  ) +
  scale_fill_manual(
    values = cell_colors,
    guide = "none"
  ) +
  scale_y_discrete(
    labels = cell_labels,
    drop = FALSE
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.02, 0.06))
  ) +
  labs(
    x = expression(italic(ERG)~expression),
    y = NULL
  ) +
  theme_classic(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8),
    axis.title.x = element_text(size = 9),
    axis.ticks.y = element_blank(),
    legend.position = "none",
    plot.margin = margin(3, 5, 3, 4)
  )

ggsave(
  file.path(
    output_dir,
    "Figure4G_ERG_expression_violin.pdf"
  ),
  p,
  width = 1.10,
  height = 2.75,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    output_dir,
    "Figure4G_ERG_expression_violin.png"
  ),
  p,
  width = 1.10,
  height = 2.75,
  units = "in",
  dpi = 300,
  bg = "white"
)

fwrite(
  plot_dt[, .(
    cell_type = as.character(cell_type),
    ERG_expression
  )],
  file.path(
    source_dir,
    "Figure4G_ERG_expression_violin_source_data.tsv"
  ),
  sep = "\t"
)

cat("Wrote Figure 4G ERG expression violin.\n")
