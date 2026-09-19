#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
})

infile <- "data/supplemental_figure2/flow/FigureS2I_ERG_CD34_MFI.csv"
figdir <- "output/supplemental_figure2/figures"
srcdir <- "output/supplemental_figure2/source_data"

dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

dat <- read_csv(infile, show_col_types = FALSE)

stopifnot(all(c("sample", "CD34_pos", "CD34_neg") %in% names(dat)))

write_csv(
  dat,
  file.path(srcdir, "FigureS2I_ERG_CD34_MFI_source_data.csv")
)

tt <- t.test(
  dat$CD34_pos,
  dat$CD34_neg,
  paired = TRUE,
  alternative = "two.sided"
)

long <- dat |>
  pivot_longer(
    cols = c(CD34_pos, CD34_neg),
    names_to = "population",
    values_to = "relative_MFI"
  ) |>
  mutate(
    population = factor(
      population,
      levels = c("CD34_pos", "CD34_neg"),
      labels = c("CD34+", "CD34-")
    )
  )

summary_dat <- long |>
  group_by(population) |>
  summarise(
    mean = mean(relative_MFI),
    sd = sd(relative_MFI),
    .groups = "drop"
  )

stats <- tibble(
  test = "Paired two-sided t-test",
  n = nrow(dat),
  t = unname(tt$statistic),
  df = unname(tt$parameter),
  p_value = tt$p.value
)

write_tsv(
  stats,
  file.path(srcdir, "FigureS2I_ERG_CD34_statistics.tsv")
)

p_label <- paste0(
  "P = ",
  format.pval(tt$p.value, digits = 2, eps = 0.001)
)

p <- ggplot(
  long,
  aes(
    x = population,
    y = relative_MFI,
    group = sample
  )
) +
  geom_line(
    color = "grey75",
    linewidth = 0.7
  ) +
  geom_point(
    color = "black",
    size = 1.8
  ) +
  geom_line(
    data = summary_dat,
    aes(x = population, y = mean, group = 1),
    inherit.aes = FALSE,
    color = "#2C5D8A",
    linewidth = 1.2
  ) +
  geom_errorbar(
    data = summary_dat,
    aes(
      x = population,
      ymin = mean - sd,
      ymax = mean + sd
    ),
    inherit.aes = FALSE,
    width = 0.09,
    color = "#2C5D8A",
    linewidth = 0.8
  ) +
  geom_point(
    data = summary_dat,
    aes(x = population, y = mean),
    inherit.aes = FALSE,
    shape = 21,
    size = 4,
    stroke = 0.8,
    fill = "#2C5D8A",
    color = "black"
  ) +
  annotate(
    "segment",
    x = 1, xend = 2,
    y = 970, yend = 970,
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = 1.5,
    y = 1010,
    label = p_label,
    size = 3.2
  ) +
  scale_y_continuous(
    limits = c(0, 1050),
    breaks = c(0, 250, 500, 750, 1000),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = expression(italic(ERG)),
    x = NULL,
    y = "Relative MFI"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.7),
    axis.ticks = element_line(color = "black", linewidth = 0.7),
    axis.text = element_text(color = "black"),
    plot.title = element_text(hjust = 0.5, margin = margin(b = 2)),
    plot.margin = margin(6, 8, 6, 6)
  )

ggsave(
  file.path(figdir, "FigureS2I_ERG_CD34_MFI.pdf"),
  p,
  width = 2.1,
  height = 2.4,
  units = "in",
  device = "pdf",
  useDingbats = FALSE
)

ggsave(
  file.path(figdir, "FigureS2I_ERG_CD34_MFI.png"),
  p,
  width = 2.1,
  height = 2.4,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat("n =", nrow(dat), "\n")
cat("P =", tt$p.value, "\n")
cat("Wrote Figure S2I.\n")
