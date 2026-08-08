#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(igraph)
  library(ggraph)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

input_dir <- "data/PECA/induction/group_differential"
figure_dir <- "output/supplemental_figure1/figures"
source_dir <- "output/supplemental_figure1/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

specific_score_cutoff <- 1.88e-4

files <- c(
  "CON-specific" = file.path(
    input_dir,
    "induction_CON.txt_specific_network.txt"
  ),
  "Shared" = file.path(
    input_dir,
    "induction_CON.txt_induction_IK1.txt_common_network.txt"
  ),
  "IK1-specific" = file.path(
    input_dir,
    "induction_IK1.txt_specific_network.txt"
  )
)

missing_files <- files[!file.exists(files)]

if (length(missing_files) > 0L) {
  stop(
    "Missing induction differential PECA files:\n",
    paste(missing_files, collapse = "\n")
  )
}

read_network <- function(file, edge_class) {
  network <- fread(file)

  required_columns <- c("TF", "TG", "corr")
  missing_columns <- setdiff(required_columns, names(network))

  if (length(missing_columns) > 0L) {
    stop(
      "Missing columns in ",
      file,
      ": ",
      paste(missing_columns, collapse = ", ")
    )
  }

  network <- network %>%
    transmute(
      TF = as.character(TF),
      TG = as.character(TG),
      corr = as.numeric(corr),
      Score = if ("Score" %in% names(network)) {
        as.numeric(network$Score)
      } else {
        NA_real_
      },
      edge_class = edge_class
    ) %>%
    filter(
      !is.na(TF),
      TF != "",
      !is.na(TG),
      TG != ""
    )

  if (edge_class %in% c("CON-specific", "IK1-specific")) {
    network <- network %>%
      filter(
        is.finite(Score),
        Score > specific_score_cutoff
      )
  }

  network %>%
    distinct(TF, TG, .keep_all = TRUE)
}

networks <- lapply(
  names(files),
  function(edge_class) {
    read_network(
      files[[edge_class]],
      edge_class
    )
  }
)

names(networks) <- names(files)

all_edges <- bind_rows(networks)
all_regulators <- unique(all_edges$TF)

edge_summary <- tibble(
  edge_class = names(networks),
  edges = vapply(networks, nrow, integer(1))
) %>%
  mutate(
    percent = 100 * edges / sum(edges)
  )

network_summary <- tibble(
  network = c("CON", "IK1", "Union"),
  edges = c(
    nrow(networks[["CON-specific"]]) +
      nrow(networks[["Shared"]]),
    nrow(networks[["IK1-specific"]]) +
      nrow(networks[["Shared"]]),
    nrow(all_edges)
  )
)

fwrite(
  as.data.table(edge_summary),
  file.path(
    source_dir,
    "FigureS1F_edge_overlap_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  as.data.table(network_summary),
  file.path(
    source_dir,
    "FigureS1F_network_edge_counts.tsv"
  ),
  sep = "\t"
)
fwrite(
  data.table(
    parameter = c(
      "specific_edge_score_cutoff",
      "shared_edge_score_filter"
    ),
    value = c(
      as.character(specific_score_cutoff),
      "none"
    )
  ),
  file.path(
    source_dir,
    "FigureS1F_analysis_parameters.tsv"
  ),
  sep = "\t"
)


fwrite(
  as.data.table(all_edges),
  file.path(
    source_dir,
    "FigureS1F_classified_TF_target_edges.tsv.gz"
  ),
  sep = "\t"
)

network_colors <- c(
  "CON-specific" = "#9ecae1",
  "Shared" = "#4f93cf",
  "IK1-specific" = "#34349b"
)

network_titles <- c(
  "CON-specific" = "CON-specific GRN",
  "Shared" = "Shared GRN",
  "IK1-specific" = "IK1-specific GRN"
)

priority_tfs <- c(
  "ERG", "SPIB", "PAX5", "SPI1",
  "ETS1", "TCF7", "EBF1", "EGR2",
  "IKZF1", "FLI1", "IRF4", "TBX21",
  "MYB", "RUNX3", "CTCF", "IRF8",
  "RUNX2", "LEF1", "POU2F2", "SP2",
  "BCL6B", "CEBPA", "WT1", "HEY2"
)

circle_polygon <- function(x0, y0, radius, group) {
  theta <- seq(
    0,
    2 * pi,
    length.out = 300
  )

  tibble(
    x = x0 + radius * cos(theta),
    y = y0 + radius * sin(theta),
    group = group
  )
}

venn_circles <- bind_rows(
  circle_polygon(-0.38, 0, 0.78, "CON"),
  circle_polygon(0.38, 0, 0.78, "IK1")
)

con_percent <- edge_summary %>%
  filter(edge_class == "CON-specific") %>%
  pull(percent)

shared_percent <- edge_summary %>%
  filter(edge_class == "Shared") %>%
  pull(percent)

ik1_percent <- edge_summary %>%
  filter(edge_class == "IK1-specific") %>%
  pull(percent)

con_total <- network_summary %>%
  filter(network == "CON") %>%
  pull(edges)

ik1_total <- network_summary %>%
  filter(network == "IK1") %>%
  pull(edges)

venn_plot <- ggplot() +
  geom_polygon(
    data = venn_circles,
    aes(
      x = x,
      y = y,
      group = group,
      fill = group
    ),
    alpha = 0.82,
    colour = "black",
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = -0.80,
    y = 0.94,
    label = paste0(
      "CON\n(",
      format(con_total, big.mark = ","),
      ")"
    ),
    size = 4.2
  ) +
  annotate(
    "text",
    x = 0.80,
    y = 0.94,
    label = paste0(
      "IK1\n(",
      format(ik1_total, big.mark = ","),
      ")"
    ),
    size = 4.2
  ) +
  annotate(
    "text",
    x = -0.67,
    y = 0,
    label = sprintf("%.1f%%", con_percent),
    colour = "white",
    size = 5
  ) +
  annotate(
    "text",
    x = 0,
    y = 0,
    label = sprintf("%.1f%%", shared_percent),
    colour = "white",
    size = 5
  ) +
  annotate(
    "text",
    x = 0.67,
    y = 0,
    label = sprintf("%.1f%%", ik1_percent),
    colour = "white",
    size = 5
  ) +
  annotate(
    "text",
    x = 0,
    y = 1.28,
    label = "TF-target gene edges",
    size = 4.5
  ) +
  scale_fill_manual(
    values = c(
      "CON" = "#9ecae1",
      "IK1" = "#34349b"
    )
  ) +
  coord_equal(
    xlim = c(-1.45, 1.45),
    ylim = c(-1.0, 1.42),
    clip = "off"
  ) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(5, 5, 5, 5)
  )

build_tf_network <- function(
    network,
    edge_class,
    seed
) {
  tf_degree <- network %>%
    count(
      TF,
      name = "target_degree"
    ) %>%
    arrange(
      desc(target_degree),
      TF
    )

  cutoff <- as.numeric(
    quantile(
      tf_degree$target_degree,
      probs = 0.75,
      na.rm = TRUE
    )
  )

  selected_tfs <- tf_degree %>%
    filter(
      target_degree >= cutoff
    ) %>%
    pull(TF)

  tf_edges <- network %>%
    filter(
      TF %in% selected_tfs,
      TG %in% selected_tfs,
      TG %in% all_regulators,
      TF != TG
    ) %>%
    transmute(
      from = TF,
      to = TG,
      corr = corr
    ) %>%
    distinct(
      from,
      to,
      .keep_all = TRUE
    )

  if (nrow(tf_edges) == 0L) {
    stop(
      "No direct TF-TF edges retained for ",
      edge_class
    )
  }

  connected_tfs <- unique(
    c(
      tf_edges$from,
      tf_edges$to
    )
  )

  node_data <- tf_degree %>%
    filter(
      TF %in% connected_tfs
    ) %>%
    arrange(
      desc(target_degree),
      TF
    ) %>%
    mutate(
      label = if_else(
        TF %in% priority_tfs |
          row_number() <= 10L,
        TF,
        NA_character_
      )
    ) %>%
    rename(
      name = TF
    )

  graph <- graph_from_data_frame(
    tf_edges,
    directed = TRUE,
    vertices = node_data
  )

  V(graph)$target_degree <-
    node_data$target_degree[
      match(
        V(graph)$name,
        node_data$name
      )
    ]

  V(graph)$label <-
    node_data$label[
      match(
        V(graph)$name,
        node_data$name
      )
    ]

  fwrite(
    as.data.table(
      node_data %>%
        mutate(
          network = edge_class,
          degree_cutoff = cutoff
        )
    ),
    file.path(
      source_dir,
      paste0(
        "FigureS1F_",
        gsub("-", "_", edge_class),
        "_nodes.tsv"
      )
    ),
    sep = "\t"
  )

  fwrite(
    as.data.table(
      tf_edges %>%
        mutate(
          network = edge_class
        )
    ),
    file.path(
      source_dir,
      paste0(
        "FigureS1F_",
        gsub("-", "_", edge_class),
        "_TF_edges.tsv"
      )
    ),
    sep = "\t"
  )

  message(
    network_titles[[edge_class]],
    ": cutoff = ",
    signif(cutoff, 4),
    "; ",
    vcount(graph),
    " TFs; ",
    ecount(graph),
    " direct TF-TF edges"
  )

  set.seed(seed)

  ggraph(
    graph,
    layout = "fr",
    niter = 3000
  ) +
    geom_edge_link(
      colour = "grey60",
      alpha = 0.68,
      linewidth = 0.8,
      arrow = grid::arrow(
        length = grid::unit(1.3, "mm"),
        type = "closed"
      ),
      end_cap = circle(
        2.4,
        "mm"
      ),
      show.legend = FALSE
    ) +
    geom_node_point(
      aes(
        size = target_degree
      ),
      shape = 21,
      fill = network_colors[[edge_class]],
      colour = "black",
      stroke = 0.8
    ) +
    geom_node_label(
      aes(
        label = label
      ),
      size = 2.8,
      colour = "black",
      fill = "white",
      label.size = 0.3,
      label.padding = grid::unit(
        0.10,
        "lines"
      ),
      label.r = grid::unit(
        0.05,
        "lines"
      ),
      repel = TRUE,
      box.padding = 0.20,
      point.padding = 0.15,
      min.segment.length = 0,
      segment.colour = "grey45",
      segment.size = 0.3,
      na.rm = TRUE
    ) +
    scale_size_area(
      max_size = 15,
      name = "TF-target\ndegree"
    ) +
    labs(
      title = network_titles[[edge_class]]
    ) +
    theme_void() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 14
      ),
      legend.position = "right",
      plot.margin = margin(
        8,
        8,
        8,
        8
      )
    )
}

ik1_network <- build_tf_network(
  networks[["IK1-specific"]],
  "IK1-specific",
  seed = 3
)

shared_network <- build_tf_network(
  networks[["Shared"]],
  "Shared",
  seed = 2
)

con_network <- build_tf_network(
  networks[["CON-specific"]],
  "CON-specific",
  seed = 1
)

network_row <- wrap_plots(
  ik1_network,
  shared_network,
  con_network,
  nrow = 1,
  widths = c(
    1,
    1.25,
    1
  )
)

combined_plot <- wrap_plots(
  venn_plot,
  network_row,
  ncol = 1,
  heights = c(
    0.8,
    1.7
  )
)

pdf_file <- file.path(
  figure_dir,
  "FigureS1F_induction_GRN_networks.pdf"
)

png_file <- file.path(
  figure_dir,
  "FigureS1F_induction_GRN_networks.png"
)

ggsave(
  filename = pdf_file,
  plot = combined_plot,
  width = 13,
  height = 8,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = png_file,
  plot = combined_plot,
  width = 13,
  height = 8,
  units = "in",
  dpi = 350,
  bg = "white"
)

cat(
  "\nSpecific-edge Score cutoff: ",
  format(
    specific_score_cutoff,
    scientific = TRUE
  ),
  "\n",
  sep = ""
)

cat("\nEdge overlap:\n")
print(edge_summary)

cat("\nNetwork totals:\n")
print(network_summary)

cat("\nSaved:\n")
cat("  ", pdf_file, "\n", sep = "")
cat("  ", png_file, "\n", sep = "")
