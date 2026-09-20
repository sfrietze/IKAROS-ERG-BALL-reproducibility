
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

exp2 <- read_tsv(
  file.path(DATADIR, "Figure9A_Exp2_rates.tsv"),
  show_col_types = FALSE
) |>
  mutate(experiment = "Exp2")

exp3 <- read_tsv(
  file.path(DATADIR, "Figure9A_Exp3_rates.tsv"),
  show_col_types = FALSE
) |>
  mutate(experiment = "Exp3")

dat <- bind_rows(
  exp2 |> select(condition, control, ERG, experiment),
  exp3 |> select(condition, control, ERG, experiment)
) |>
  mutate(
    dose = case_when(
      grepl("No 4-OHT", condition) ~ "No 4-OHT",
      grepl("Low 4-OHT", condition) ~ "Low 4-OHT",
      grepl("High 4-OHT", condition) ~ "High 4-OHT"
    )
  ) |>
  pivot_longer(
    c(control, ERG),
    names_to = "construct",
    values_to = "rate"
  ) |>
  mutate(
    construct = recode(
      construct,
      control = "ERT2-control",
      ERG = "ERT2-ERG"
    ),
    dose = factor(
      dose,
      levels = c("No 4-OHT", "Low 4-OHT", "High 4-OHT")
    ),
    experiment = factor(
      experiment,
      levels = c("Exp2", "Exp3")
    )
  )

dat_exp <- dat |>
  group_by(experiment, dose, construct) |>
  summarise(
    rate = mean(rate, na.rm = TRUE),
    .groups = "drop"
  )

mean_dat <- dat_exp |>
  group_by(dose, construct) |>
  summarise(
    mean_rate = mean(rate),
    .groups = "drop"
  )

p <- ggplot() +
  geom_hline(
    yintercept = 0,
    linewidth = 0.45,
    color = "grey65"
  ) +
  geom_line(
    data = dat_exp,
    aes(
      x = dose,
      y = rate,
      group = interaction(construct, experiment),
      color = construct
    ),
    linewidth = 0.65,
    alpha = 0.65
  ) +
  geom_point(
    data = dat_exp,
    aes(
      x = dose,
      y = rate,
      color = construct,
      shape = experiment
    ),
    size = 2.6
  ) +
  geom_line(
    data = mean_dat,
    aes(
      x = dose,
      y = mean_rate,
      group = construct,
      color = construct
    ),
    linewidth = 1.15
  ) +
  scale_color_manual(
    values = c(
      "ERT2-control" = "#666666",
      "ERT2-ERG" = "#C83E35"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Exp2" = 16,
      "Exp3" = 17
    )
  ) +
  labs(
    x = NULL,
    y = "Rate of change in dsRed+ cells (% per day)",
    color = NULL,
    shape = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 11)
  )

stats_wide <- dat_exp |>
  select(experiment, dose, construct, rate) |>
  pivot_wider(
    names_from = construct,
    values_from = rate
  )

stats9a <- stats_wide |>
  group_by(dose) |>
  summarise(
    n_experiments = n(),
    mean_control = mean(`ERT2-control`),
    mean_ERG = mean(`ERT2-ERG`),
    paired_t_p = t.test(
      `ERT2-control`,
      `ERT2-ERG`,
      paired = TRUE
    )$p.value,
    .groups = "drop"
  )

ggsave(
  file.path(OUTDIR, "Figure9A_ERG_growth.pdf"),
  p,
  width = 4.5,
  height = 4
)

ggsave(
  file.path(OUTDIR, "Figure9A_ERG_growth.png"),
  p,
  width = 4.5,
  height = 4,
  dpi = 300
)

write_tsv(
  dat_exp,
  file.path(SDIR, "Figure9A_individual_experiment_rates.tsv")
)

write_tsv(
  mean_dat,
  file.path(SDIR, "Figure9A_mean_rates.tsv")
)

write_tsv(
  stats9a,
  file.path(SDIR, "Figure9A_statistics.tsv")
)

cat("\nFigure 9A\n")
print(stats9a)
