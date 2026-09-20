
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

make_plot <- function(dat, condition_levels, colors, ylab) {

  dat <- dat |>
    mutate(
      condition = factor(condition, levels = condition_levels)
    )

  ggplot(
    dat,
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
    scale_color_manual(values = colors) +
    labs(
      x = NULL,
      y = ylab,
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
}

experiment_means <- function(dat, value_cols) {
  dat |>
    group_by(experiment) |>
    summarise(
      across(all_of(value_cols), ~mean(.x, na.rm = TRUE)),
      .groups = "drop"
    )
}

c_wide <- read_tsv(
  file.path(DATADIR, "Figure9C_CD34_ERG_raw.tsv"),
  show_col_types = FALSE
) |>
  mutate(
    pair = row_number(),
    experiment = case_when(
      pair %in% c(1, 2, 5, 6, 11, 12) ~ "Exp1",
      pair %in% c(9, 10) ~ "Exp2",
      pair %in% c(3, 4, 7, 8) ~ "Exp3"
    )
  )

c_long <- c_wide |>
  pivot_longer(
    c(ERG_no_4OHT, ERG_low_4OHT),
    names_to = "condition",
    values_to = "relative_MFI"
  ) |>
  mutate(
    condition = recode(
      condition,
      ERG_no_4OHT = "ERG, no 4-OHT",
      ERG_low_4OHT = "ERG + low 4-OHT"
    )
  )

p9c <- make_plot(
  c_long,
  c("ERG, no 4-OHT", "ERG + low 4-OHT"),
  c(
    "ERG, no 4-OHT" = "#9E9E9E",
    "ERG + low 4-OHT" = "#C51B29"
  ),
  "Relative CD34 MFI"
)

c_exp <- experiment_means(
  c_wide,
  c("ERG_no_4OHT", "ERG_low_4OHT")
)

tt_c <- t.test(
  c_exp$ERG_no_4OHT,
  c_exp$ERG_low_4OHT,
  paired = TRUE
)

stats_c <- data.frame(
  comparison = "ERG, no 4-OHT vs ERG + low 4-OHT",
  n_experiments = nrow(c_exp),
  paired_t_p = tt_c$p.value
)

f_wide <- read_tsv(
  file.path(DATADIR, "Figure9F_CD34_rescue_raw.tsv"),
  show_col_types = FALSE
) |>
  mutate(pair = row_number())

f_long <- f_wide |>
  pivot_longer(
    c(Baseline, IK1, IK1_ERG),
    names_to = "condition",
    values_to = "relative_MFI"
  ) |>
  mutate(
    condition = recode(
      condition,
      IK1_ERG = "IK1 + ERG"
    )
  )

p9f <- make_plot(
  f_long,
  c("Baseline", "IK1", "IK1 + ERG"),
  c(
    "Baseline" = "#808080",
    "IK1" = "#2166AC",
    "IK1 + ERG" = "#C51B29"
  ),
  "Relative CD34 MFI"
)

f_exp <- experiment_means(
  f_wide,
  c("Baseline", "IK1", "IK1_ERG")
)

friedman_f <- friedman.test(
  as.matrix(f_exp[, c("Baseline", "IK1", "IK1_ERG")])
)

tt_f1 <- t.test(
  f_exp$Baseline,
  f_exp$IK1,
  paired = TRUE
)

tt_f2 <- t.test(
  f_exp$IK1,
  f_exp$IK1_ERG,
  paired = TRUE
)

stats_f <- data.frame(
  test = c(
    "Friedman",
    "Baseline vs IK1",
    "IK1 vs IK1 + ERG"
  ),
  p_value = c(
    friedman_f$p.value,
    tt_f1$p.value,
    tt_f2$p.value
  )
)

h_wide <- read_tsv(
  file.path(DATADIR, "Figure9H_CD43_rescue_raw.tsv"),
  show_col_types = FALSE
) |>
  mutate(pair = row_number())

h_long <- h_wide |>
  pivot_longer(
    c(Baseline, IK1, IK1_ERG_low, IK1_ERG_high),
    names_to = "condition",
    values_to = "relative_MFI"
  ) |>
  mutate(
    condition = recode(
      condition,
      IK1_ERG_low = "IK1 + ERG low",
      IK1_ERG_high = "IK1 + ERG high"
    )
  )

p9h <- make_plot(
  h_long,
  c(
    "Baseline",
    "IK1",
    "IK1 + ERG low",
    "IK1 + ERG high"
  ),
  c(
    "Baseline" = "#808080",
    "IK1" = "#2166AC",
    "IK1 + ERG low" = "#EF8A62",
    "IK1 + ERG high" = "#B2182B"
  ),
  "Relative CD43 MFI"
)

h_exp <- experiment_means(
  h_wide,
  c(
    "Baseline",
    "IK1",
    "IK1_ERG_low",
    "IK1_ERG_high"
  )
)

friedman_h <- friedman.test(
  as.matrix(
    h_exp[, c(
      "Baseline",
      "IK1",
      "IK1_ERG_low",
      "IK1_ERG_high"
    )]
  )
)

tt_h1 <- t.test(
  h_exp$Baseline,
  h_exp$IK1,
  paired = TRUE
)

tt_h2 <- t.test(
  h_exp$IK1,
  h_exp$IK1_ERG_low,
  paired = TRUE
)

tt_h3 <- t.test(
  h_exp$IK1,
  h_exp$IK1_ERG_high,
  paired = TRUE
)

stats_h <- data.frame(
  test = c(
    "Friedman",
    "Baseline vs IK1",
    "IK1 vs IK1 + ERG low",
    "IK1 vs IK1 + ERG high"
  ),
  p_value = c(
    friedman_h$p.value,
    tt_h1$p.value,
    tt_h2$p.value,
    tt_h3$p.value
  )
)

ggsave(
  file.path(OUTDIR, "Figure9C_CD34_ERG_effect.pdf"),
  p9c, width = 3.5, height = 4
)

ggsave(
  file.path(OUTDIR, "Figure9C_CD34_ERG_effect.png"),
  p9c, width = 3.5, height = 4, dpi = 300
)

ggsave(
  file.path(OUTDIR, "Figure9F_CD34_rescue.pdf"),
  p9f, width = 4.5, height = 4
)

ggsave(
  file.path(OUTDIR, "Figure9F_CD34_rescue.png"),
  p9f, width = 4.5, height = 4, dpi = 300
)

ggsave(
  file.path(OUTDIR, "Figure9H_CD43_rescue.pdf"),
  p9h, width = 5.5, height = 4
)

ggsave(
  file.path(OUTDIR, "Figure9H_CD43_rescue.png"),
  p9h, width = 5.5, height = 4, dpi = 300
)

write_tsv(c_long, file.path(SDIR, "Figure9C_CD34_values.tsv"))
write_tsv(c_exp,  file.path(SDIR, "Figure9C_CD34_experiment_means.tsv"))
write_tsv(stats_c, file.path(SDIR, "Figure9C_statistics.tsv"))

write_tsv(f_long, file.path(SDIR, "Figure9F_CD34_values.tsv"))
write_tsv(f_exp,  file.path(SDIR, "Figure9F_CD34_experiment_means.tsv"))
write_tsv(stats_f, file.path(SDIR, "Figure9F_statistics.tsv"))

write_tsv(h_long, file.path(SDIR, "Figure9H_CD43_values.tsv"))
write_tsv(h_exp,  file.path(SDIR, "Figure9H_CD43_experiment_means.tsv"))
write_tsv(stats_h, file.path(SDIR, "Figure9H_statistics.tsv"))

cat("\nFigure 9C\n")
print(stats_c)

cat("\nFigure 9F\n")
print(stats_f)

cat("\nFigure 9H\n")
print(stats_h)
