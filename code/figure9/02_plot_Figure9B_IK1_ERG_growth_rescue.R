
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
  file.path(DATADIR, "Figure9B_Exp2_GFP_rates.tsv"),
  show_col_types = FALSE
) |>
  mutate(experiment = "Exp2")

exp3 <- read_tsv(
  file.path(DATADIR, "Figure9B_Exp3_GFP_rates.tsv"),
  show_col_types = FALSE
) |>
  mutate(experiment = "Exp3")

dat <- bind_rows(exp2, exp3) |>
  transmute(
    experiment,
    OHT = case_when(
      grepl("No 4-OHT", OHT) ~ "No 4-OHT",
      grepl("Low 4-OHT", OHT) ~ "Low 4-OHT",
      grepl("High 4-OHT", OHT) ~ "High 4-OHT"
    ),
    IK1,
    IK1_ERG
  ) |>
  pivot_longer(
    c(IK1, IK1_ERG),
    names_to = "condition",
    values_to = "slope"
  ) |>
  mutate(
    condition = recode(
      condition,
      IK1 = "IK1",
      IK1_ERG = "IK1 + ERG"
    ),
    condition = factor(
      condition,
      levels = c("IK1", "IK1 + ERG")
    ),
    OHT = factor(
      OHT,
      levels = c("No 4-OHT", "Low 4-OHT", "High 4-OHT")
    ),
    experiment = factor(
      experiment,
      levels = c("Exp2", "Exp3")
    )
  )

p <- ggplot(
  dat,
  aes(
    x = condition,
    y = slope,
    group = interaction(experiment, OHT)
  )
) +
  geom_line(
    aes(color = OHT),
    linewidth = 0.7,
    alpha = 0.8
  ) +
  geom_point(
    aes(
      color = OHT,
      shape = experiment
    ),
    size = 3
  ) +
  scale_shape_manual(
    values = c(
      "Exp2" = 16,
      "Exp3" = 17
    )
  ) +
  scale_color_manual(
    values = c(
      "No 4-OHT" = "#7A7A7A",
      "Low 4-OHT" = "#56B4E9",
      "High 4-OHT" = "#0072B2"
    )
  ) +
  labs(
    x = NULL,
    y = "Rate of change in GFP+ cells within dsRed+ cells (% per day)",
    color = "4-OHT",
    shape = "Experiment"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 11)
  )

wide <- dat |>
  select(experiment, OHT, condition, slope) |>
  pivot_wider(
    names_from = condition,
    values_from = slope
  )

tt <- t.test(
  wide$IK1,
  wide$`IK1 + ERG`,
  paired = TRUE
)

stats9b <- data.frame(
  comparison = "IK1 vs IK1 + ERG",
  n_pairs = nrow(wide),
  mean_IK1 = mean(wide$IK1),
  mean_IK1_ERG = mean(wide$`IK1 + ERG`),
  paired_t_p = tt$p.value
)

ggsave(
  file.path(OUTDIR, "Figure9B_IK1_ERG_growth_rescue.pdf"),
  p,
  width = 4.5,
  height = 4
)

ggsave(
  file.path(OUTDIR, "Figure9B_IK1_ERG_growth_rescue.png"),
  p,
  width = 4.5,
  height = 4,
  dpi = 300
)

write_tsv(
  dat,
  file.path(SDIR, "Figure9B_growth_values.tsv")
)

write_tsv(
  wide,
  file.path(SDIR, "Figure9B_paired_values.tsv")
)

write_tsv(
  stats9b,
  file.path(SDIR, "Figure9B_statistics.tsv")
)

cat("\nFigure 9B\n")
print(stats9b)
