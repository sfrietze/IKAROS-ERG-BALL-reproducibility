#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(igraph)
  library(ggplot2)
  library(ggrepel)
})

input_dir <- "data/PECA/bulk/sample_networks"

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
    "PDX2",
    "MXP5",
    "LAX7",
    "LAX7R",
    "MXP2",
    "SF05",
    "IAH8R",
    "ICN1",
    "JFK10R"
  ),
  group = c(
    rep("IK6", 4),
    rep("WT", 5)
  )
)

calculate_degree <- function(
    sample,
    group
) {
  network_file <- file.path(
    input_dir,
    sample,
    paste0(
      sample,
      "_network.txt"
    )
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
    " (",
    group,
    "): ",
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
      group = group,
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
        group = sample_table$group[i]
      )
    }
  )
)

degree_complete <- degree_by_sample %>%
  complete(
    TF,
    nesting(
      sample,
      group,
      score_cutoff,
      retained_edges
    ),
    fill = list(
      degree = 0
    )
  )

degree_summary <- degree_complete %>%
  group_by(
    TF,
    group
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
      sample
    ),
    .groups = "drop"
  ) %>%
  pivot_wider(
    id_cols = TF,
    names_from = group,
    values_from = c(
      mean_degree,
      sd_degree,
      n_cell_lines
    )
  ) %>%
  transmute(
    TF,
    WT_mean = mean_degree_WT,
    IK6_mean = mean_degree_IK6,
    WT_sd = sd_degree_WT,
    IK6_sd = sd_degree_IK6,
    WT_n = n_cell_lines_WT,
    IK6_n = n_cell_lines_IK6,
    degree_change =
      IK6_mean - WT_mean,
    absolute_degree_difference =
      abs(degree_change)
  ) %>%
  arrange(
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
    "FigureS1I_bulk_degree_by_sample.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  as.data.table(
    degree_summary
  ),
  file.path(
    source_dir,
    "FigureS1I_bulk_WT_IK6_mean_degree.tsv"
  ),
  sep = "\t"
)

analysis_parameters <- degree_complete %>%
  distinct(
    sample,
    group,
    score_cutoff,
    retained_edges
  ) %>%
  arrange(
    group,
    sample
  )

fwrite(
  as.data.table(
    analysis_parameters
  ),
  file.path(
    source_dir,
    "FigureS1I_analysis_parameters.tsv"
  ),
  sep = "\t"
)

label_tfs <- c(
  "ETV5",
  "ELK3",
  "TBX21",
  "RUNX3",
  "TCF4",
  "EBF1",
  "FLI1",
  "SPIB",
  "ERG",
  "PAX5",
  "SPI1",
  "IKZF1",
  "IRF4",
  "IRF8",
  "ETS1",
  "FOXO1",
  "RUNX2",
  "CTCF",
  "MYB"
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
    plot_df$WT_mean,
    plot_df$IK6_mean,
    na.rm = TRUE
  ) * 20
) / 20

colour_max <- max(
  plot_df$absolute_degree_difference,
  na.rm = TRUE
)

p <- ggplot(
  plot_df,
  aes(
    x = WT_mean,
    y = IK6_mean,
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
    size = 2.7
  ) +
  geom_text_repel(
    aes(
      label = label
    ),
    size = 3.3,
    colour = "black",
    seed = 1,
    na.rm = TRUE,
    max.overlaps = Inf,
    box.padding = 0.20,
    point.padding = 0.10,
    min.segment.length = 0,
    segment.colour = "black",
    segment.size = 0.3
  ) +
  scale_colour_gradient(
    low = "#C7E9EF",
    high = "#991B1B",
    limits = c(
      0,
      colour_max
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
    x = "WT mean normalized degree",
    y = "IK6 mean normalized degree"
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

pdf_file <- file.path(
  figure_dir,
  "FigureS1I_bulk_WT_IK6_degree_scatter.pdf"
)

png_file <- file.path(
  figure_dir,
  "FigureS1I_bulk_WT_IK6_degree_scatter.png"
)

ggsave(
  filename = pdf_file,
  plot = p,
  width = 5.5,
  height = 5,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = png_file,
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
cat("  ", pdf_file, "\n", sep = "")
cat("  ", png_file, "\n", sep = "")
cat(
  "  ",
  file.path(
    source_dir,
    "FigureS1I_bulk_WT_IK6_mean_degree.tsv"
  ),
  "\n",
  sep = ""
)
