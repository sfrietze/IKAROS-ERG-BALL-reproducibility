#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
})

project_dir <- normalizePath(".", mustWork = TRUE)

input_file <- file.path(
  project_dir,
  "output",
  "figure5",
  "source_data",
  "Figure5D_profile_values.tsv"
)

out_file <- file.path(
  project_dir,
  "output",
  "figure5",
  "Figure5D_aggregate_profiles.pdf"
)

source_file <- file.path(
  project_dir,
  "output",
  "figure5",
  "source_data",
  "Figure5D_aggregate_profile_source_data.tsv"
)

stopifnot(file.exists(input_file))

df_fixed <- read_tsv(
  input_file,
  skip = 2,
  col_names = FALSE,
  show_col_types = FALSE
)

df_fixed <- df_fixed %>%
  rename_with(
    ~ c(
      "sample",
      "region_group",
      paste0("bin", seq_len(ncol(df_fixed) - 2))
    )
  )

df_long <- df_fixed %>%
  pivot_longer(
    cols = starts_with("bin"),
    names_to = "bin",
    values_to = "signal"
  ) %>%
  mutate(
    bin = as.integer(str_remove(bin, "bin")),
    condition = case_when(
      str_detect(sample, "CON") ~ "CON",
      str_detect(sample, "IK1") ~ "IK1",
      TRUE ~ NA_character_
    ),
    mark = case_when(
      str_detect(sample, regex("ATAC", ignore_case = TRUE)) ~ "ATAC",
      str_detect(sample, "H3K27ac") ~ "H3K27ac",
      str_detect(sample, "H3K27me3") ~ "H3K27me3",
      str_detect(sample, "H3K9me3") ~ "H3K9me3",
      str_detect(sample, "IKZF1") ~ "IKAROS",
      str_detect(sample, "ERG") ~ "ERG",
      TRUE ~ NA_character_
    ),
    region_group = region_group %>%
      str_remove("_centered\\.bed$") %>%
      str_replace_all("_", " "),
    distance_kb = -2.5 +
      (bin - 1) * 5 / (max(bin) - 1)
  ) %>%
  filter(
    !is.na(mark),
    !is.na(condition)
  ) %>%
  mutate(
    mark = factor(
      mark,
      levels = c(
        "ATAC",
        "H3K27ac",
        "H3K27me3",
        "H3K9me3",
        "IKAROS",
        "ERG"
      )
    ),
    region_group = factor(
      region_group,
      levels = c(
        "H3K27ac up",
        "H3K27ac down",
        "H3K27me3 up",
        "H3K27me3 down",
        "H3K9me3 up",
        "H3K9me3 down"
      )
    ),
    sample_group = paste(mark, condition, sep = "_")
  )

custom_colors <- c(
  "ATAC_CON" = "#74C476",
  "ATAC_IK1" = "#238B45",
  "H3K27ac_CON" = "grey65",
  "H3K27ac_IK1" = "grey20",
  "H3K27me3_CON" = "grey65",
  "H3K27me3_IK1" = "grey20",
  "H3K9me3_CON" = "grey65",
  "H3K9me3_IK1" = "grey20",
  "IKAROS_CON" = "#6BAED6",
  "IKAROS_IK1" = "#2171B5",
  "ERG_CON" = "#FCAE91",
  "ERG_IK1" = "#CB181D"
)

p <- ggplot(
  df_long,
  aes(
    x = distance_kb,
    y = signal,
    color = sample_group
  )
) +
  geom_line(linewidth = 0.75) +
  facet_grid(
    region_group ~ mark,
    scales = "free_y"
  ) +
  scale_color_manual(values = custom_colors) +
  scale_x_continuous(
    breaks = c(-2.5, 0, 2.5),
    labels = c("-2.5", "0", "2.5")
  ) +
  labs(
    x = "Distance to peak center (kb)",
    y = "Mean normalized signal"
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text.x = element_text(size = 9),
    strip.text.y = element_text(size = 9),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    legend.position = "none",
    panel.spacing = unit(0.15, "lines")
  )

ggsave(
  filename = out_file,
  plot = p,
  width = 8.4,
  height = 8.2,
  units = "in",
  device = cairo_pdf
)

write_tsv(df_long, source_file)

message("Figure written to: ", out_file)
message(
  "H3K9me3 values reflect the documented 100-fold display scaling ",
  "applied during derived BigWig generation."
)
