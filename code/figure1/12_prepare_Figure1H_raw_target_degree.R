#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
})

input_dir <- "data/PECA/induction/sample_networks"
source_dir <- "output/figure1/source_data"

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

calculate_target_degree <- function(
    sample,
    cell_line,
    condition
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

  target_degree <- filtered_network %>%
    count(
      TF,
      name = "target_degree"
    )

  result <- tibble(
    TF = regulators
  ) %>%
    left_join(
      target_degree,
      by = "TF"
    ) %>%
    mutate(
      target_degree = replace_na(
        target_degree,
        0L
      ),
      sample = sample,
      cell_line = cell_line,
      condition = condition,
      score_cutoff = score_cutoff,
      retained_edges = nrow(
        filtered_network
      )
    )

  message(
    sample,
    ": ",
    nrow(filtered_network),
    " retained edges; median Score cutoff = ",
    signif(
      score_cutoff,
      5
    ),
    "; maximum target degree = ",
    max(
      result$target_degree,
      na.rm = TRUE
    )
  )

  result
}

target_degree_by_sample <- bind_rows(
  lapply(
    seq_len(
      nrow(sample_table)
    ),
    function(i) {
      calculate_target_degree(
        sample = sample_table$sample[i],
        cell_line = sample_table$cell_line[i],
        condition = sample_table$condition[i]
      )
    }
  )
)

target_degree_complete <- target_degree_by_sample %>%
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
      target_degree = 0L
    )
  )

target_degree_by_cell_line <- target_degree_complete %>%
  select(
    TF,
    cell_line,
    condition,
    target_degree
  ) %>%
  pivot_wider(
    id_cols = c(
      TF,
      cell_line
    ),
    names_from = condition,
    values_from = target_degree,
    values_fill = 0
  ) %>%
  transmute(
    cell_line,
    TF,
    CON_target_degree = CON,
    IK1_target_degree = IK1,
    target_degree_change =
      IK1_target_degree -
      CON_target_degree,
    absolute_target_degree_change =
      abs(
        target_degree_change
      )
  ) %>%
  arrange(
    cell_line,
    desc(
      absolute_target_degree_change
    ),
    TF
  )

target_degree_mean <- target_degree_by_cell_line %>%
  group_by(TF) %>%
  summarise(
    CON_mean_target_degree = mean(
      CON_target_degree,
      na.rm = TRUE
    ),
    IK1_mean_target_degree = mean(
      IK1_target_degree,
      na.rm = TRUE
    ),
    CON_sd_target_degree = sd(
      CON_target_degree,
      na.rm = TRUE
    ),
    IK1_sd_target_degree = sd(
      IK1_target_degree,
      na.rm = TRUE
    ),
    n_cell_lines = n_distinct(
      cell_line
    ),
    .groups = "drop"
  ) %>%
  mutate(
    target_degree_change =
      IK1_mean_target_degree -
      CON_mean_target_degree,
    absolute_target_degree_change =
      abs(
        target_degree_change
      )
  ) %>%
  arrange(
    desc(
      absolute_target_degree_change
    ),
    TF
  )

fwrite(
  as.data.table(
    target_degree_complete
  ),
  file.path(
    source_dir,
    "Figure1H_target_degree_by_sample.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  as.data.table(
    target_degree_by_cell_line
  ),
  file.path(
    source_dir,
    "Figure1H_target_degree_by_cell_line.tsv"
  ),
  sep = "\t"
)

fwrite(
  as.data.table(
    target_degree_mean
  ),
  file.path(
    source_dir,
    "Figure1H_mean_target_degree.tsv"
  ),
  sep = "\t"
)

cat("\nLargest target-degree changes:\n")

print(
  as.data.table(
    target_degree_mean
  )[
    1:min(
      30L,
      .N
    )
  ]
)

cat("\nSelected TFs:\n")

print(
  as.data.table(
    target_degree_mean
  )[
    TF %in% c(
      "SPIB",
      "PAX5",
      "EBF1",
      "ETS1",
      "IKZF1",
      "ERG",
      "MYB",
      "TBX21",
      "FLI1",
      "IRF4",
      "KLF6"
    )
  ][
    order(
      -absolute_target_degree_change
    )
  ]
)

cat("\nSaved:\n")
cat(
  "  ",
  file.path(
    source_dir,
    "Figure1H_target_degree_by_sample.tsv.gz"
  ),
  "\n",
  sep = ""
)
cat(
  "  ",
  file.path(
    source_dir,
    "Figure1H_target_degree_by_cell_line.tsv"
  ),
  "\n",
  sep = ""
)
cat(
  "  ",
  file.path(
    source_dir,
    "Figure1H_mean_target_degree.tsv"
  ),
  "\n",
  sep = ""
)
