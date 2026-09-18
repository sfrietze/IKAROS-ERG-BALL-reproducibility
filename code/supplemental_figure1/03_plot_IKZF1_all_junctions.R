suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

infile <- "output/supplemental_figure1/source_data/IKZF1_selected_junctions.tsv"
outdir <- "output/supplemental_figure1/figures"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

d <- fread(infile)

junction_levels <- c(
  "E1-E2_canonical",
  "E2-E3_canonical",
  "E3-E4_canonical",
  "E3-E5_skip_E4",
  "E3-E8_skip_E4-E7",
  "E4-E5_canonical",
  "E4-E8_skip_E5-E7",
  "E5-E6_canonical",
  "E6-E7_canonical",
  "E7-E8_canonical"
)

junction_labels <- c(
  "E1–E2",
  "E2–E3",
  "E3–E4",
  "E3–E5",
  "E3–E8",
  "E4–E5",
  "E4–E8",
  "E5–E6",
  "E6–E7",
  "E7–E8"
)

d[, junction := factor(
  junction,
  levels = junction_levels,
  labels = junction_labels
)]

d[, cell_line := factor(cell_line, levels = c("MXP5", "PDX2"))]
d[, condition := factor(condition, levels = c("CON", "IK1"))]

d[, sample_short := paste(condition, paste0("R", replicate), sep = "\n")]

d[, sample_short := factor(
  sample_short,
  levels = c(
    "CON\nR1",
    "CON\nR2",
    "IK1\nR1",
    "IK1\nR2"
  )
)]

p <- ggplot(
  d,
  aes(
    x = sample_short,
    y = junction,
    fill = junction_fraction
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.5
  ) +
  geom_text(
    aes(label = percent(junction_fraction, accuracy = 1)),
    size = 3
  ) +
  facet_grid(
    . ~ cell_line,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "black",
    labels = percent_format(accuracy = 1),
    limits = c(0, max(d$junction_fraction, na.rm = TRUE))
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Fraction of\nselected junction reads"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(
      size = 9,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 9,
      color = "black"
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "right",
    plot.margin = margin(5, 5, 5, 5)
  )

ggsave(
  file.path(outdir, "FigureS1B_IKZF1_junction_usage.pdf"),
  p,
  width = 6.8,
  height = 4.8,
  device = cairo_pdf
)

ggsave(
  file.path(outdir, "FigureS1B_IKZF1_junction_usage.png"),
  p,
  width = 6.8,
  height = 4.8,
  dpi = 600,
  bg = "white"
)
