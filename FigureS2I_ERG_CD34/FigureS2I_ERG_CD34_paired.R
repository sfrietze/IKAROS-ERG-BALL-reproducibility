library(ggplot2)
library(tidyr)
library(dplyr)

output_dir <- "FigureS2I_ERG_CD34"

dat <- data.frame(
  sample = factor(paste0("Sample_", 1:8)),
  CD34_pos = c(570, 897, 542, 875, 338, 487, 343, 583),
  CD34_neg = c(100, 138, 100, 72, 100, 107, 95, 100)
)

write.csv(
  dat,
  file.path(output_dir, "FigureS2I_ERG_CD34_values.csv"),
  row.names = FALSE
)

differences <- dat$CD34_pos - dat$CD34_neg

shapiro_result <- shapiro.test(differences)

paired_t_result <- t.test(
  dat$CD34_pos,
  dat$CD34_neg,
  paired = TRUE,
  alternative = "two.sided"
)

paired_wilcox_result <- wilcox.test(
  dat$CD34_pos,
  dat$CD34_neg,
  paired = TRUE,
  alternative = "two.sided",
  exact = FALSE
)

sink(file.path(output_dir, "FigureS2I_ERG_CD34_statistics.txt"))

cat("Values used\n")
print(dat)

cat("\nPaired differences: CD34+ minus CD34-\n")
print(differences)

cat("\nShapiro-Wilk test of paired differences\n")
print(shapiro_result)

cat("\nTwo-sided paired t-test\n")
print(paired_t_result)

cat("\nTwo-sided paired Wilcoxon signed-rank test\n")
print(paired_wilcox_result)

sink()

print(shapiro_result)
print(paired_t_result)
print(paired_wilcox_result)

long <- dat |>
  pivot_longer(
    cols = c(CD34_pos, CD34_neg),
    names_to = "population",
    values_to = "relative_mfi"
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
    mean = mean(relative_mfi),
    sd = sd(relative_mfi),
    .groups = "drop"
  )

# Select the test to display on the plot.
# Change this to "wilcoxon" if that is the prespecified analysis.
test_to_plot <- "paired_t"

if (test_to_plot == "paired_t") {
  p_value <- paired_t_result$p.value
} else if (test_to_plot == "wilcoxon") {
  p_value <- paired_wilcox_result$p.value
} else {
  stop("test_to_plot must be 'paired_t' or 'wilcoxon'")
}

p_label <- paste0(
  "P = ",
  format.pval(
    p_value,
    digits = 2,
    eps = 0.001
  )
)

plot_obj <- ggplot(
  long,
  aes(
    x = population,
    y = relative_mfi,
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
    aes(
      x = population,
      y = mean,
      group = 1
    ),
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
    aes(
      x = population,
      y = mean
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 4,
    stroke = 0.8,
    fill = "#2C5D8A",
    color = "black"
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 2,
    y = 970,
    yend = 970,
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
    axis.line = element_line(
      color = "black",
      linewidth = 0.7
    ),
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.7
    ),
    axis.text = element_text(color = "black"),
    plot.title = element_text(
      hjust = 0.5,
      margin = margin(b = 2)
    ),
    plot.margin = margin(6, 8, 6, 6)
  )

print(plot_obj)

ggsave(
  filename = file.path(
    output_dir,
    "FigureS2I_ERG_CD34_paired.pdf"
  ),
  plot = plot_obj,
  width = 2.1,
  height = 2.4,
  units = "in",
  device = "pdf",
  useDingbats = FALSE
)

ggsave(
  filename = file.path(
    output_dir,
    "FigureS2I_ERG_CD34_paired.png"
  ),
  plot = plot_obj,
  width = 2.1,
  height = 2.4,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat("\nCreated:\n")
cat(
  file.path(output_dir, "FigureS2I_ERG_CD34_paired.pdf"),
  "\n"
)
cat(
  file.path(output_dir, "FigureS2I_ERG_CD34_paired.png"),
  "\n"
)
cat(
  file.path(output_dir, "FigureS2I_ERG_CD34_statistics.txt"),
  "\n"
)
