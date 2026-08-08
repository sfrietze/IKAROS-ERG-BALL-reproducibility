#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(igraph)
  library(ggraph)
  library(ggplot2)
})

degree_file <- "output/figure1/source_data/Figure1H_mean_target_degree.tsv"
edge_file <- "output/supplemental_figure1/source_data/FigureS1F_classified_TF_target_edges.tsv.gz"

figure_dir <- "output/figure1/figures"
source_dir <- "output/figure1/source_data"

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

required_files <- c(
  degree_file,
  edge_file
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0L) {
  stop(
    "Missing input files:\n",
    paste(
      missing_files,
      collapse = "\n"
    )
  )
}

display_tfs <- c(
  "ETS1",
  "TCF7",
  "EGR2",
  "EBF1",
  "IKZF1",
  "SPIB",
  "PAX5",
  "ELK3",
  "WT1",
  "LEF1",
  "MYB",
  "IRF4",
  "FLI1",
  "ERG",
  "TBX21",
  "GFI1",
  "CEBPA",
  "HEY2"
)

degree_table <- fread(
  degree_file
)

required_degree_columns <- c(
  "TF",
  "CON_mean_target_degree",
  "IK1_mean_target_degree",
  "target_degree_change",
  "absolute_target_degree_change"
)

missing_degree_columns <- setdiff(
  required_degree_columns,
  names(degree_table)
)

if (length(missing_degree_columns) > 0L) {
  stop(
    "Missing target-degree columns: ",
    paste(
      missing_degree_columns,
      collapse = ", "
    )
  )
}

node_table <- degree_table[
  TF %in% display_tfs,
  .(
    name = as.character(TF),
    CON_target_degree =
      as.numeric(CON_mean_target_degree),
    IK1_target_degree =
      as.numeric(IK1_mean_target_degree),
    target_degree_change =
      as.numeric(target_degree_change),
    absolute_target_degree_change =
      as.numeric(absolute_target_degree_change)
  )
]

missing_display_tfs <- setdiff(
  display_tfs,
  node_table$name
)

if (length(missing_display_tfs) > 0L) {
  stop(
    "Displayed TFs missing from target-degree table: ",
    paste(
      missing_display_tfs,
      collapse = ", "
    )
  )
}

node_table[
  ,
  condition := fifelse(
    target_degree_change > 0,
    "IK1",
    fifelse(
      target_degree_change < 0,
      "CON",
      "Unchanged"
    )
  )
]

node_table[
  ,
  normalized_change :=
    absolute_target_degree_change /
    max(
      absolute_target_degree_change,
      na.rm = TRUE
    )
]

node_table[
  ,
  condition := factor(
    condition,
    levels = c(
      "CON",
      "IK1",
      "Unchanged"
    )
  )
]

classified_edges <- fread(
  edge_file
)

required_edge_columns <- c(
  "TF",
  "TG"
)

missing_edge_columns <- setdiff(
  required_edge_columns,
  names(classified_edges)
)

if (length(missing_edge_columns) > 0L) {
  stop(
    "Missing TF-target edge columns: ",
    paste(
      missing_edge_columns,
      collapse = ", "
    )
  )
}

tf_target_edges <- classified_edges[
  TF %in% display_tfs &
    !is.na(TF) &
    TF != "" &
    !is.na(TG) &
    TG != "",
  .(
    TF = as.character(TF),
    TG = as.character(TG)
  )
]

tf_target_edges <- unique(
  tf_target_edges,
  by = c(
    "TF",
    "TG"
  )
)

target_tf_membership <- tf_target_edges[
  ,
  .(
    TFs = list(
      sort(
        unique(TF)
      )
    )
  ),
  by = TG
]

target_tf_membership <- target_tf_membership[
  lengths(TFs) >= 2L
]

pair_list <- lapply(
  target_tf_membership$TFs,
  function(tf_set) {
    pair_matrix <- t(
      combn(
        tf_set,
        2
      )
    )

    data.table(
      from = pair_matrix[, 1],
      to = pair_matrix[, 2]
    )
  }
)

tf_pair_edges <- rbindlist(
  pair_list
)[
  ,
  .(
    shared_targets = .N
  ),
  by = .(
    from,
    to
  )
]

tf_pair_edges[
  ,
  pair_key := paste(
    pmin(
      from,
      to
    ),
    pmax(
      from,
      to
    ),
    sep = "__"
  )
]

tf_pair_edges <- unique(
  tf_pair_edges,
  by = "pair_key"
)

tf_pair_edges[
  ,
  pair_key := NULL
]

minimum_shared_targets <- max(
  1L,
  as.integer(
    floor(
      quantile(
        tf_pair_edges$shared_targets,
        probs = 0.20,
        na.rm = TRUE,
        names = FALSE
      )
    )
  )
)

plot_edges <- tf_pair_edges[
  shared_targets >= minimum_shared_targets
]

graph <- graph_from_data_frame(
  d = plot_edges[
    ,
    .(
      from,
      to,
      shared_targets
    )
  ],
  directed = FALSE,
  vertices = node_table
)

isolated_tfs <- setdiff(
  node_table$name,
  V(graph)$name
)

if (length(isolated_tfs) > 0L) {
  graph <- add_vertices(
    graph,
    nv = length(isolated_tfs),
    name = isolated_tfs
  )
}

V(graph)$condition <- node_table$condition[
  match(
    V(graph)$name,
    node_table$name
  )
]

V(graph)$normalized_change <-
  node_table$normalized_change[
    match(
      V(graph)$name,
      node_table$name
    )
  ]

V(graph)$target_degree_change <-
  node_table$target_degree_change[
    match(
      V(graph)$name,
      node_table$name
    )
  ]

condition_colors <- c(
  "CON" = "#9ecae1",
  "IK1" = "#3182bd",
  "Unchanged" = "grey80"
)

set.seed(13)

layout_table <- create_layout(
  graph,
  layout = "fr",
  weights = E(graph)$shared_targets,
  niter = 3000
)

layout_table <- layout_table %>%
  mutate(
    x = case_when(
      condition == "IK1" ~ x - 0.30,
      condition == "CON" ~ x + 0.30,
      TRUE ~ x
    )
  )

p <- ggraph(
  layout_table
) +
  geom_edge_link(
    aes(
      width = shared_targets
    ),
    colour = "grey75",
    alpha = 0.55,
    lineend = "round",
    show.legend = FALSE
  ) +
  scale_edge_width_continuous(
    range = c(
      0.35,
      1.6
    )
  ) +
  geom_node_point(
    aes(
      size = normalized_change,
      fill = condition
    ),
    shape = 21,
    colour = "black",
    stroke = 1.0
  ) +
  geom_node_text(
    aes(
      label = name
    ),
    size = 3.7,
    repel = TRUE,
    box.padding = 0.45,
    point.padding = 0.20,
    min.segment.length = 0,
    segment.colour = "grey55",
    segment.linewidth = 0.35
  ) +
  scale_fill_manual(
    values = condition_colors,
    breaks = c(
      "CON",
      "IK1"
    ),
    labels = c(
      "CON",
      "IK1"
    ),
    drop = FALSE,
    name = NULL
  ) +
  scale_size_continuous(
    range = c(
      3.5,
      14
    ),
    limits = c(
      0,
      1
    ),
    breaks = c(
      0.05,
      0.25,
      0.50,
      1.00
    ),
    labels = c(
      "0.05",
      "0.25",
      "0.50",
      "1.00"
    ),
    name = expression(
      "|"*Delta~"target degree"*"|"
    )
  ) +
  guides(
    fill = guide_legend(
      order = 1,
      override.aes = list(
        size = 5
      )
    ),
    size = guide_legend(
      order = 2,
      override.aes = list(
        fill = "white",
        colour = "black"
      )
    )
  ) +
  coord_cartesian(
    clip = "off"
  ) +
  theme_void(
    base_size = 12
  ) +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(
      size = 11
    ),
    legend.text = element_text(
      size = 10
    ),
    plot.margin = margin(
      20,
      35,
      20,
      25
    )
  )

pdf_file <- file.path(
  figure_dir,
  "Figure1G_GRN_network.pdf"
)

png_file <- file.path(
  figure_dir,
  "Figure1G_GRN_network.png"
)

node_file <- file.path(
  source_dir,
  "Figure1G_GRN_network_nodes.tsv"
)

edge_output_file <- file.path(
  source_dir,
  "Figure1G_GRN_network_edges.tsv"
)

parameter_file <- file.path(
  source_dir,
  "Figure1G_GRN_network_parameters.tsv"
)

ggsave(
  filename = pdf_file,
  plot = p,
  width = 6.5,
  height = 6.5,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = png_file,
  plot = p,
  width = 6.5,
  height = 6.5,
  units = "in",
  dpi = 600,
  bg = "white"
)

fwrite(
  node_table[
    ,
    .(
      TF = name,
      CON_target_degree,
      IK1_target_degree,
      target_degree_change,
      absolute_target_degree_change,
      normalized_change,
      condition = as.character(condition)
    )
  ],
  node_file,
  sep = "\t"
)

fwrite(
  plot_edges[
    order(
      -shared_targets,
      from,
      to
    )
  ],
  edge_output_file,
  sep = "\t"
)

fwrite(
  data.table(
    parameter = c(
      "displayed_TFs",
      "TF_pair_definition",
      "minimum_shared_targets",
      "node_color",
      "node_size",
      "edge_width"
    ),
    value = c(
      paste(
        display_tfs,
        collapse = ","
      ),
      "number of distinct predicted target genes shared by each TF pair",
      as.character(
        minimum_shared_targets
      ),
      "sign of IK1 minus CON mean target degree",
      "absolute target-degree change normalized to the largest displayed change",
      "number of shared predicted target genes"
    )
  ),
  parameter_file,
  sep = "\t"
)

cat("\nDisplayed TFs:\n")

print(
  node_table[
    order(
      -absolute_target_degree_change
    )
  ]
)

cat("\nTF-pair network:\n")
cat(
  "  TF nodes: ",
  vcount(graph),
  "\n",
  sep = ""
)
cat(
  "  TF-pair edges: ",
  ecount(graph),
  "\n",
  sep = ""
)
cat(
  "  Minimum shared targets: ",
  minimum_shared_targets,
  "\n",
  sep = ""
)

cat("\nSaved:\n")
cat("  ", pdf_file, "\n", sep = "")
cat("  ", png_file, "\n", sep = "")
cat("  ", node_file, "\n", sep = "")
cat("  ", edge_output_file, "\n", sep = "")
cat("  ", parameter_file, "\n", sep = "")
