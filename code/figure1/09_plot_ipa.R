#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
})

input_file <- "data/ipa/ipa_upstream_regulators_tf.csv"
selected_file <- "data/ipa/figure1d_selected_regulators.csv"
output_dir <- "output/figure1/figures"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

ipa <- read_csv(
  input_file,
  show_col_types = FALSE
) %>%
  mutate(
    `Predicted Activation State` = if_else(
      is.na(`Predicted Activation State`),
      "Activated",
      `Predicted Activation State`
    ),
    Regulator = toupper(`Upstream Regulator`),
    Direction = `Predicted Activation State`,
    Score = as.numeric(`Activation z-score`),
    pval = as.numeric(`p-value of overlap`)
  )

selected <- bind_rows(
  ipa %>%
    filter(Direction == "Activated") %>%
    arrange(pval) %>%
    slice_head(n = 8),
  ipa %>%
    filter(Direction == "Inhibited") %>%
    arrange(pval) %>%
    slice_head(n = 8)
) %>%
  select(Regulator, Score, pval, Direction)

write_csv(selected, selected_file)

plot_data <- selected %>%
  arrange(Score) %>%
  mutate(
    Regulator = factor(Regulator, levels = Regulator)
  )

colors <- c(
  Activated = "#BC412B",
  Inhibited = "#577AB2"
)

p <- ggplot(
  plot_data,
  aes(
    x = Score,
    y = Regulator,
    fill = Direction
  )
) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = colors) +
  labs(
    x = "Activation Z-score",
    y = NULL,
    title = "Upstream Regulator"
  ) +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.7
    ),
    axis.line = element_blank(),
    axis.text = element_text(color = "black"),
    axis.ticks = element_line(color = "black"),
    plot.title = element_text(hjust = 0.5),
    legend.position = "bottom",
    legend.title = element_blank()
  )

ggsave(
  file.path(output_dir, "Figure1D_IPA.pdf"),
  p,
  width = 4.2,
  height = 4.8,
  device = cairo_pdf
)

ggsave(
  file.path(output_dir, "Figure1D_IPA.png"),
  p,
  width = 4.2,
  height = 4.8,
  dpi = 600
)

cat("IPA regulators:", nrow(ipa), "\n")
cat("Figure regulators:", nrow(selected), "\n")
cat("Activated:", sum(selected$Direction == "Activated"), "\n")
cat("Inhibited:", sum(selected$Direction == "Inhibited"), "\n")
