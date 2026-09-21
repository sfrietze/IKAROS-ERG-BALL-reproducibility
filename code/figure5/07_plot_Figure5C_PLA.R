suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

project_dir <- normalizePath(
  ".",
  mustWork = TRUE
)

data_dir <- file.path(
  project_dir,
  "data",
  "figure5",
  "PLA"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure5"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

cells_file <- file.path(data_dir, "Figure5C_PLA_all_nuclei.tsv")

image_file <- file.path(data_dir, "Figure5C_PLA_image_summary.tsv")

min_cells_per_image <- 5

group_order <- c(
  "IKZF1–IgG",
  "IKZF1–ERG",
  "IKZF1–IKZF1",
  "IKZF1–DNMT1"
)

group_colors <- c(
  "IKZF1–IgG" = "#B8B8C8",
  "IKZF1–ERG" = "#4C78A8",
  "IKZF1–IKZF1" = "#59A14F",
  "IKZF1–DNMT1" = "#E15759"
)

cells <- read_tsv(
  cells_file,
  show_col_types = FALSE
) %>%
  mutate(
    Group = factor(
      Group,
      levels = group_order
    )
  )

image_summary <- read_tsv(
  image_file,
  show_col_types = FALSE
) %>%
  mutate(
    Group = factor(
      Group,
      levels = group_order
    ),
    include = n_cells >= min_cells_per_image
  )

excluded_images <- image_summary %>%
  filter(!include)

if (nrow(excluded_images) > 0) {
  message(
    "Excluded images with fewer than ",
    min_cells_per_image,
    " nuclei:"
  )

  print(
    excluded_images %>%
      select(
        Group,
        Image_ID,
        n_cells
      )
  )
}

image_plot_df <- image_summary %>%
  filter(include)

included_ids <- image_plot_df$Image_ID

cell_plot_df <- cells %>%
  filter(
    Image_ID %in% included_ids
  )

igg_values <- image_plot_df %>%
  filter(Group == "IKZF1–IgG") %>%
  pull(mean_MFI)

comparison_results <- lapply(
  group_order[-1],
  function(group_name) {
    values <- image_plot_df %>%
      filter(Group == group_name) %>%
      pull(mean_MFI)

    test <- wilcox.test(
      values,
      igg_values,
      exact = FALSE
    )

    tibble(
      group = group_name,
      comparison = paste(
        group_name,
        "vs IKZF1–IgG"
      ),
      n_group = length(values),
      n_IgG = length(igg_values),
      p_value = test$p.value
    )
  }
) %>%
  bind_rows() %>%
  mutate(
    p_adjusted_BH = p.adjust(
      p_value,
      method = "BH"
    ),
    p_label = case_when(
      p_adjusted_BH < 0.001 ~ "P < 0.001",
      TRUE ~ paste0(
        "P = ",
        formatC(
          p_adjusted_BH,
          format = "f",
          digits = 3
        )
      )
    )
  )

write_tsv(
  comparison_results,
  file.path(
    source_dir,
    "PLA_panelB_image_level_statistics.tsv"
  )
)

write_tsv(
  image_plot_df,
  file.path(
    source_dir,
    "PLA_panelB_image_level_source_data.tsv"
  )
)

write_tsv(
  cell_plot_df,
  file.path(
    source_dir,
    "PLA_panelC_nucleus_level_source_data.tsv"
  )
)

y_max_B <- max(
  image_plot_df$mean_MFI,
  na.rm = TRUE
)

bracket_df <- comparison_results %>%
  mutate(
    x_start = 1,
    x_end = match(
      group,
      group_order
    ),
    y = y_max_B * c(
      1.10,
      1.22,
      1.34
    )
  )

pB <- ggplot(
  image_plot_df,
  aes(
    x = Group,
    y = mean_MFI
  )
) +
  geom_boxplot(
    width = 0.52,
    outlier.shape = NA,
    linewidth = 0.75,
    fill = "white",
    color = "black"
  ) +
  geom_jitter(
    aes(
      fill = Group
    ),
    shape = 21,
    width = 0.08,
    size = 3.2,
    stroke = 0.45,
    color = "black",
    alpha = 0.95
  ) +
  geom_segment(
    data = bracket_df,
    aes(
      x = x_start,
      xend = x_end,
      y = y,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.55
  ) +
  geom_segment(
    data = bracket_df,
    aes(
      x = x_start,
      xend = x_start,
      y = y,
      yend = y - y_max_B * 0.025
    ),
    inherit.aes = FALSE,
    linewidth = 0.55
  ) +
  geom_segment(
    data = bracket_df,
    aes(
      x = x_end,
      xend = x_end,
      y = y,
      yend = y - y_max_B * 0.025
    ),
    inherit.aes = FALSE,
    linewidth = 0.55
  ) +
  geom_text(
    data = bracket_df,
    aes(
      x = (x_start + x_end) / 2,
      y = y + y_max_B * 0.025,
      label = p_label
    ),
    inherit.aes = FALSE,
    size = 3.4
  ) +
  scale_fill_manual(
    values = group_colors,
    guide = "none"
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.02,
        0.22
      )
    )
  ) +
  labs(
    title = "B",
    x = NULL,
    y = "Mean PLA fluorescence per nucleus\n(image-level mean)"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 20,
      hjust = 0
    ),
    axis.text.x = element_text(
      angle = 25,
      hjust = 1,
      size = 11
    ),
    axis.text.y = element_text(
      size = 11
    ),
    axis.title.y = element_text(
      size = 12,
      margin = margin(r = 8)
    ),
    axis.line = element_line(
      linewidth = 0.7
    ),
    axis.ticks = element_line(
      linewidth = 0.7
    ),
    plot.margin = margin(
      8,
      12,
      8,
      8
    )
  )

pC <- ggplot(
  cell_plot_df,
  aes(
    x = Group,
    y = Mean
  )
) +
  geom_violin(
    aes(
      fill = Group
    ),
    width = 0.82,
    trim = FALSE,
    scale = "width",
    alpha = 0.22,
    color = "grey35",
    linewidth = 0.55
  ) +
  geom_jitter(
    aes(
      color = Group
    ),
    width = 0.16,
    height = 0,
    size = 0.85,
    alpha = 0.28
  ) +
  stat_summary(
    fun = median,
    geom = "crossbar",
    width = 0.40,
    linewidth = 0.8,
    color = "black"
  ) +
  scale_fill_manual(
    values = group_colors,
    guide = "none"
  ) +
  scale_color_manual(
    values = group_colors,
    guide = "none"
  ) +
  labs(
    title = "C",
    x = NULL,
    y = "PLA fluorescence per nucleus"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 20,
      hjust = 0
    ),
    axis.text.x = element_text(
      angle = 25,
      hjust = 1,
      size = 11
    ),
    axis.text.y = element_text(
      size = 11
    ),
    axis.title.y = element_text(
      size = 12,
      margin = margin(r = 8)
    ),
    axis.line = element_line(
      linewidth = 0.7
    ),
    axis.ticks = element_line(
      linewidth = 0.7
    ),
    plot.margin = margin(
      8,
      8,
      8,
      12
    )
  )

combined <- pB + pC +
  plot_layout(
    widths = c(
      1,
      1.08
    )
  )

ggsave(
  filename = file.path(
    outdir,
    "Figure5C_PLA_quantification.pdf"
  ),
  plot = combined,
  width = 12,
  height = 6.2,
  units = "in",
  device = cairo_pdf
)

ggsave(
  filename = file.path(
    outdir,
    "Figure5C_PLA_quantification.png"
  ),
  plot = combined,
  width = 12,
  height = 6.2,
  units = "in",
  dpi = 600
)

print(
  image_plot_df %>%
    group_by(Group) %>%
    summarise(
      n_images = n(),
      total_nuclei = sum(n_cells),
      median_image_MFI = median(mean_MFI),
      .groups = "drop"
    )
)

print(comparison_results)

message(
  "Written:
",
  file.path(outdir, "Figure5C_PLA_quantification.pdf"), "
",
  file.path(outdir, "Figure5C_PLA_quantification.png")
)
