#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(igraph)
  library(ggplot2)
  library(ggrepel)
})

input_dir <- "data/PECA/induction/sample_networks"

figure_dir <- "output/figure1/figures"
source_dir <- "output/figure1/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

sample_table <- tibble(
  sample = c(
    "MXP5_CON",
    "MXP5_IK1",
    "PDX2_CON",
    "PDX2_IK1"
  ),
  cell_line = c(
    "MXP5",
    "MXP5",
    "PDX2",
    "PDX2"
  ),
  condition = c(
    "CON",
    "IK1",
    "CON",
    "IK1"
  )
)

calculate_degree <- function(
    sample,
    cell_line,
    condition
) {
  filename <- file.path(
    input_dir,
    sample,
    paste0(sample, "_network.txt")
  )

  if (!file.exists(filename)) {
    stop("Missing PECA network file: ", filename)
  }

  network <- fread(filename)

  required_columns <- c(
    "TF",
    "TG",
    "Score"
  )

  missing_columns <- setdiff(
    required_columns,
    names(network)
  )

  if (length(missing_columns) > 0L) {
    stop(
      filename,
      " is missing columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  regulators <- unique(
    as.character(network$TF)
  )

  score_cutoff <- quantile(
    network$Score,
    probs = 0.5,
    na.rm = TRUE,
    names = FALSE
  )

  filtered <- network %>%
    filter(
      !is.na(Score),
      is.finite(Score),
      Score > score_cutoff,
      !is.na(TF),
      TF != "",
      !is.na(TG),
      TG != ""
    ) %>%
    distinct(
      TF,
      TG,
      .keep_all = TRUE
    )

  graph <- graph_from_data_frame(
    filtered %>%
      select(TF, TG),
    directed = TRUE
  )

  degree_values <- degree(
    graph,
    mode = "all",
    normalized = TRUE
  )

  message(
    sample,
    ": ",
    nrow(filtered),
    " retained edges; ",
    vcount(graph),
    " nodes; median Score cutoff = ",
    signif(score_cutoff, 5)
  )

  tibble(
    TF = regulators
  ) %>%
    mutate(
      degree = unname(
        degree_values[TF]
      ),
      degree = replace_na(
        degree,
        0
      ),
      sample = sample,
      cell_line = cell_line,
      condition = condition,
      score_cutoff = score_cutoff,
      retained_edges = nrow(filtered)
    )
}

degree_by_sample <- bind_rows(
  lapply(
    seq_len(nrow(sample_table)),
    function(i) {
      calculate_degree(
        sample = sample_table$sample[i],
        cell_line = sample_table$cell_line[i],
        condition = sample_table$condition[i]
      )
    }
  )
)

degree_complete <- degree_by_sample %>%
  complete(
    TF,
    nesting(
      sample,
      cell_line,
      condition,
      score_cutoff,
      retained_edges
    ),
    fill = list(
      degree = 0
    )
  )

degree_by_cell_line <- degree_complete %>%
  select(
    TF,
    cell_line,
    condition,
    degree
  ) %>%
  pivot_wider(
    id_cols = c(
      TF,
      cell_line
    ),
    names_from = condition,
    values_from = degree,
    values_fill = 0
  ) %>%
  transmute(
    cell_line,
    TF,
    CON_degree = CON,
    IK1_degree = IK1,
    degree_change = IK1_degree - CON_degree,
    absolute_degree_difference =
      abs(degree_change)
  )

degree_summary <- degree_complete %>%
  group_by(
    TF,
    condition
  ) %>%
  summarise(
    mean_degree = mean(
      degree,
      na.rm = TRUE
    ),
    sd_degree = sd(
      degree,
      na.rm = TRUE
    ),
    n_cell_lines = n_distinct(
      cell_line
    ),
    .groups = "drop"
  ) %>%
  pivot_wider(
    id_cols = TF,
    names_from = condition,
    values_from = c(
      mean_degree,
      sd_degree,
      n_cell_lines
    )
  ) %>%
  transmute(
    TF,
    CON_mean = mean_degree_CON,
    IK1_mean = mean_degree_IK1,
    CON_sd = sd_degree_CON,
    IK1_sd = sd_degree_IK1,
    CON_n = n_cell_lines_CON,
    IK1_n = n_cell_lines_IK1,
    degree_change = IK1_mean - CON_mean,
    absolute_degree_difference =
      abs(degree_change)
  ) %>%
  arrange(
    desc(absolute_degree_difference),
    TF
  )

fwrite(
  as.data.table(degree_complete),
  file.path(
    source_dir,
    "Figure1F_induction_degree_by_sample.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  as.data.table(degree_by_cell_line),
  file.path(
    source_dir,
    "Figure1F_induction_degree_by_cell_line.tsv"
  ),
  sep = "\t"
)

fwrite(
  as.data.table(degree_summary),
  file.path(
    source_dir,
    "Figure1F_induction_mean_degree.tsv"
  ),
  sep = "\t"
)

label_tfs <- c(
  "SPIB",
  "ETS1",
  "SPI1",
  "SP2",
  "CTCF",
  "ETS2",
  "TCF4",
  "ERF",
  "ELK3",
  "HEY2",
  "IRF4",
  "FLI1",
  "LEF1",
  "TBX21",
  "MYB",
  "IKZF1",
  "ERG",
  "PAX5"
)

plot_df <- degree_summary %>%
  mutate(
    label = if_else(
      TF %in% label_tfs,
      TF,
      NA_character_
    )
  )

axis_max <- ceiling(
  max(
    plot_df$CON_mean,
    plot_df$IK1_mean,
    na.rm = TRUE
  ) * 20
) / 20

p <- ggplot(
  plot_df,
  aes(
    x = CON_mean,
    y = IK1_mean,
    colour = absolute_degree_difference
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "#F02828",
    linewidth = 0.8
  ) +
  geom_point(
    size = 2.7
  ) +
  geom_text_repel(
    aes(label = label),
    size = 3.4,
    colour = "black",
    seed = 1,
    na.rm = TRUE,
    max.overlaps = Inf,
    min.segment.length = 0,
    box.padding = 0.2,
    point.padding = 0.1,
    segment.colour = "black",
    segment.linewidth = 0.3
  ) +
  scale_colour_gradient(
    low = "#C7E9EF",
    high = "#991B1B",
    limits = c(
      0,
      max(
        plot_df$absolute_degree_difference,
        na.rm = TRUE
      )
    ),
    name = "Degree Difference\n(Absolute)"
  ) +
  scale_x_continuous(
    limits = c(-0.02, axis_max),
    breaks = seq(
      0,
      axis_max,
      by = 0.25
    ),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(
    limits = c(-0.02, axis_max),
    breaks = seq(
      0,
      axis_max,
      by = 0.25
    ),
    expand = expansion(mult = 0)
  ) +
  coord_equal(
    clip = "off"
  ) +
  labs(
    x = "Mean Degree Centrality (CON)",
    y = "Mean Degree Centrality (IK1)"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    axis.line = element_line(
      linewidth = 0.8,
      colour = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.7,
      colour = "black"
    ),
    axis.text = element_text(
      colour = "black"
    ),
    legend.title = element_text(
      size = 10
    ),
    legend.text = element_text(
      size = 9
    ),
    plot.margin = margin(
      8,
      20,
      8,
      8
    )
  )

ggsave(
  filename = file.path(
    figure_dir,
    "Figure1F_induction_mean_degree.pdf"
  ),
  plot = p,
  width = 5.5,
  height = 5,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = file.path(
    figure_dir,
    "Figure1F_induction_mean_degree.png"
  ),
  plot = p,
  width = 5.5,
  height = 5,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("\nSelected TF values:\n")

print(
  degree_summary %>%
    filter(
      TF %in% label_tfs
    ),
  n = Inf
)

cat("\nSaved:\n")
cat(
  "  ",
  file.path(
    figure_dir,
    "Figure1F_induction_mean_degree.pdf"
  ),
  "\n",
  sep = ""
)
cat(
  "  ",
  file.path(
    source_dir,
    "Figure1F_induction_mean_degree.tsv"
  ),
  "\n",
  sep = ""
)
