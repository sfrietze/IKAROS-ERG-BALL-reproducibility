
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

DATADIR <- "data/figure9/source_data"
OUTDIR  <- "output/figure9"
SDIR    <- file.path(OUTDIR, "source_data")

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SDIR, recursive = TRUE, showWarnings = FALSE)

d <- read_tsv(
  file.path(DATADIR, "Figure9D_ITGA6_raw.tsv"),
  show_col_types = FALSE
) |>
  mutate(
    experiment = case_when(
      grepl("Exp 2", experiment_day) ~ "Exp2",
      grepl("Exp 3", experiment_day) ~ "Exp3",
      grepl("Exp 4", experiment_day) ~ "Exp4"
    )
  ) |>
  filter(
    complete.cases(
      control_noOHT,
      control_lowOHT,
      ERG_noOHT,
      ERG_lowOHT
    )
  )

d_no <- d |>
  select(
    experiment, experiment_day, sample,
    Control = control_noOHT,
    ERG = ERG_noOHT
  ) |>
  pivot_longer(
    c(Control, ERG),
    names_to = "construct",
    values_to = "relative_MFI"
  ) |>
  mutate(OHT = "No 4-OHT")

d_low <- d |>
  select(
    experiment, experiment_day, sample,
    Control = control_lowOHT,
    ERG = ERG_lowOHT
  ) |>
  pivot_longer(
    c(Control, ERG),
    names_to = "construct",
    values_to = "relative_MFI"
  ) |>
  mutate(OHT = "Low 4-OHT")

d_plot <- bind_rows(d_no, d_low) |>
  mutate(
    construct = factor(construct, levels = c("Control", "ERG")),
    OHT = factor(OHT, levels = c("No 4-OHT", "Low 4-OHT")),
    experiment = factor(experiment, levels = c("Exp2", "Exp3", "Exp4")),
    pair_id = paste(experiment_day, sample, OHT, sep = "_")
  )

p9d <- ggplot(
  d_plot,
  aes(
    x = construct,
    y = relative_MFI,
    group = pair_id
  )
) +
  geom_line(
    color = "grey70",
    linewidth = 0.6
  ) +
  geom_point(
    aes(
      color = construct,
      shape = experiment
    ),
    size = 3.2
  ) +
  facet_wrap(~OHT, nrow = 1) +
  scale_color_manual(
    values = c(
      "Control" = "#707070",
      "ERG" = "#C83E35"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Exp2" = 16,
      "Exp3" = 17,
      "Exp4" = 15
    )
  ) +
  labs(
    x = NULL,
    y = "Relative ITGA6 MFI",
    color = NULL,
    shape = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(size = 10)
  )

d_wide <- d_plot |>
  select(
    experiment,
    OHT,
    construct,
    relative_MFI
  ) |>
  pivot_wider(
    names_from = construct,
    values_from = relative_MFI
  )

stats_d <- d_wide |>
  group_by(OHT) |>
  summarise(
    n_experiments = n(),
    mean_control = mean(Control),
    mean_ERG = mean(ERG),
    paired_t_p = t.test(Control, ERG, paired = TRUE)$p.value,
    .groups = "drop"
  ) |>
  mutate(
    paired_t_p_Holm = p.adjust(paired_t_p, method = "holm")
  )

g_wide <- read_tsv(
  file.path(DATADIR, "Figure9G_ITGA6_rescue_raw.tsv"),
  show_col_types = FALSE
) |>
  mutate(pair = row_number())

g_long <- g_wide |>
  pivot_longer(
    c(Baseline, IK1, IK1_ERG),
    names_to = "condition",
    values_to = "relative_MFI"
  ) |>
  mutate(
    condition = recode(
      condition,
      IK1_ERG = "IK1 + ERG"
    ),
    condition = factor(
      condition,
      levels = c("Baseline", "IK1", "IK1 + ERG")
    )
  )

p9g <- ggplot(
  g_long,
  aes(
    x = condition,
    y = relative_MFI,
    group = pair
  )
) +
  geom_line(
    color = "grey70",
    linewidth = 0.6
  ) +
  geom_point(
    aes(color = condition),
    size = 3
  ) +
  scale_color_manual(
    values = c(
      "Baseline" = "#808080",
      "IK1" = "#2166AC",
      "IK1 + ERG" = "#C51B29"
    )
  ) +
  labs(
    x = NULL,
    y = "Relative ITGA6 MFI",
    color = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      vjust = 1
    )
  )

friedman_g <- friedman.test(
  as.matrix(
    g_wide[, c("Baseline", "IK1", "IK1_ERG")]
  )
)

tt_g1 <- t.test(
  g_wide$Baseline,
  g_wide$IK1,
  paired = TRUE
)

tt_g2 <- t.test(
  g_wide$IK1,
  g_wide$IK1_ERG,
  paired = TRUE
)

stats_g <- data.frame(
  test = c(
    "Friedman",
    "Baseline vs IK1",
    "IK1 vs IK1 + ERG"
  ),
  p_value = c(
    friedman_g$p.value,
    tt_g1$p.value,
    tt_g2$p.value
  )
)

ggsave(
  file.path(OUTDIR, "Figure9D_ITGA6_control_vs_ERG.pdf"),
  p9d, width = 5, height = 4
)

ggsave(
  file.path(OUTDIR, "Figure9D_ITGA6_control_vs_ERG.png"),
  p9d, width = 5, height = 4, dpi = 300
)

ggsave(
  file.path(OUTDIR, "Figure9G_ITGA6_rescue.pdf"),
  p9g, width = 4.5, height = 4
)

ggsave(
  file.path(OUTDIR, "Figure9G_ITGA6_rescue.png"),
  p9g, width = 4.5, height = 4, dpi = 300
)

write_tsv(d_plot, file.path(SDIR, "Figure9D_ITGA6_values.tsv"))
write_tsv(d_wide, file.path(SDIR, "Figure9D_ITGA6_paired_values.tsv"))
write_tsv(stats_d, file.path(SDIR, "Figure9D_statistics.tsv"))

write_tsv(g_long, file.path(SDIR, "Figure9G_ITGA6_values.tsv"))
write_tsv(stats_g, file.path(SDIR, "Figure9G_statistics.tsv"))

cat("\nFigure 9D\n")
print(stats_d)

cat("\nFigure 9G\n")
print(stats_g)
