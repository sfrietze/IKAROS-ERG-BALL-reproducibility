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

figure_dir <- "output/supplemental_figure1/figures"
source_dir <- "output/supplemental_figure1/source_data"

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  source_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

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
  network_file <- file.path(
    input_dir,
    sample,
    paste0(sample, "_network.txt")
  )

  if (!file.exists(network_file)) {
    stop(
      "Missing PECA network file: ",
      network_file
    )
  }

  network <- fread(network_file)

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
      network_file,
      " is missing columns: ",
      paste(
        missing_columns,
        collapse = ", "
      )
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

  filtered_network <- network %>%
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

  if (nrow(filtered_network) == 0L) {
    stop(
      "No edges remained after filtering: ",
      network_file
    )
  }

  network_graph <- graph_from_data_frame(
    filtered_network %>%
      select(
        TF,
        TG
      ),
    directed = TRUE
  )

  degree_values <- degree(
    network_graph,
    mode = "all",
    normalized = TRUE
  )

  message(
    sample,
    ": ",
    nrow(filtered_network),
    " retained edges; ",
    vcount(network_graph),
    " nodes; median Score cutoff = ",
    signif(
      score_cutoff,
      5
    )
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
      retained_edges = nrow(
        filtered_network
      )
    )
}

degree_by_sample <- bind_rows(
  lapply(
    seq_len(
      nrow(sample_table)
    ),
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

cell_line_degree <- degree_complete %>%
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
    degree_change =
      IK1_degree - CON_degree,
    absolute_degree_difference =
      abs(degree_change)
  ) %>%
  arrange(
    cell_line,
    desc(
      absolute_degree_difference
    ),
    TF
  )

fwrite(
  as.data.table(
    degree_complete
  ),
  file.path(
    source_dir,
    "FigureS1E_induction_degree_by_sample.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  as.data.table(
    cell_line_degree
  ),
  file.path(
    source_dir,
    "FigureS1E_induction_cell_line_degree.tsv"
  ),
  sep = "\t"
)

label_tfs <- c(
  "SPIB",
  "PAX5",
  "ERG",
  "TBX21",
  "IKZF1",
  "MYB",
  "FLI1",
  "IRF4",
  "SPI1",
  "ETS1",
  "TCF7",
  "EBF1",
  "EGR2",
  "LEF1",
  "TCF4",
  "ETS2",
  "ERF",
  "ELK3",
  "HEY2",
  "CTCF"
)

plot_df <- cell_line_degree %>%
  mutate(
    cell_line = factor(
      cell_line,
      levels = c(
        "MXP5",
        "PDX2"
      )
    ),
    label = if_else(
      TF %in% label_tfs,
      TF,
      NA_character_
    )
  )

axis_max <- ceiling(
  max(
    plot_df$CON_degree,
    plot_df$IK1_degree,
    na.rm = TRUE
  ) * 20
) / 20

color_max <- max(
  plot_df$absolute_degree_difference,
  na.rm = TRUE
)

p <- ggplot(
  plot_df,
  aes(
    x = CON_degree,
    y = IK1_degree,
    colour =
      absolute_degree_difference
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
    size = 2.5
  ) +
  geom_text_repel(
    aes(
      label = label
    ),
    size = 3.1,
    colour = "black",
    seed = 1,
    na.rm = TRUE,
    max.overlaps = Inf,
    min.segment.length = 0,
    box.padding = 0.18,
    point.padding = 0.08,
    segment.colour = "black",
    segment.size = 0.25
  ) +
  facet_wrap(
    ~cell_line,
    nrow = 1
  ) +
  scale_colour_gradient(
    low = "#C7E9EF",
    high = "#991B1B",
    limits = c(
      0,
      color_max
    ),
    name = paste0(
      "Degree Difference\n",
      "(Absolute)"
    )
  ) +
  scale_x_continuous(
    limits = c(
      -0.02,
      axis_max
    ),
    breaks = seq(
      0,
      axis_max,
      by = 0.25
    ),
    expand = expansion(
      mult = 0
    )
  ) +
  scale_y_continuous(
    limits = c(
      -0.02,
      axis_max
    ),
    breaks = seq(
      0,
      axis_max,
      by = 0.25
    ),
    expand = expansion(
      mult = 0
    )
  ) +
  coord_equal(
    clip = "off"
  ) +
  labs(
    x = "Degree Centrality (CON)",
    y = "Degree Centrality (IK1)"
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),
    axis.line = element_blank(),
    axis.ticks = element_line(
      linewidth = 0.6,
      colour = "black"
    ),
    axis.text = element_text(
      colour = "black"
    ),
    strip.background = element_rect(
      fill = "grey90",
      colour = "black",
      linewidth = 0.7
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.title = element_text(
      size = 10
    ),
    legend.text = element_text(
      size = 9
    ),
    plot.margin = margin(
      8,
      18,
      8,
      8
    )
  )

pdf_file <- file.path(
  figure_dir,
  "FigureS1E_induction_cell_line_degree.pdf"
)

png_file <- file.path(
  figure_dir,
  "FigureS1E_induction_cell_line_degree.png"
)

ggsave(
  filename = pdf_file,
  plot = p,
  width = 8.2,
  height = 4.2,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = png_file,
  plot = p,
  width = 8.2,
  height = 4.2,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("\nSelected TF values:\n")

print(
  cell_line_degree %>%
    filter(
      TF %in% label_tfs
    ) %>%
    arrange(
      cell_line,
      desc(
        absolute_degree_difference
      )
    ),
  n = Inf
)

cat("\nSaved:\n")
cat(
  "  ",
  pdf_file,
  "\n",
  sep = ""
)
cat(
  "  ",
  png_file,
  "\n",
  sep = ""
)
cat(
  "  ",
  file.path(
    source_dir,
    "FigureS1E_induction_cell_line_degree.tsv"
  ),
  "\n",
  sep = ""
)
