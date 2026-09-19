#!/usr/bin/env Rscript

# Figure 1E: differential TF footprint scores

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

input_file <- "output/supplemental_tables/TableS5_TOBIAS_footprinting_results.tsv.gz"
output_dir <- "output/figure1"
figure_dir <- file.path(output_dir, "figures")
source_dir <- file.path(output_dir, "source_data")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

tfs <- c(
  "SP1", "NRF1", "KLF6", "KLF5", "ZEB2", "ZEB1", "MAZ", "CTCF",
  "TEAD4", "STAT3", "BCL6", "RBPJ1", "ZNF189", "PU.1", "IKZF1", "ERG"
)

dt <- fread(input_file)

plot_dt <- dt[
  TF %in% tfs,
  .SD[which.min(pvalue)],
  by = TF
]

plot_dt[, score := -footprint_score_change]
plot_dt[, direction := ifelse(score > 0, "Activated", "Inhibited")]

plot_dt[, TF := factor(
  TF,
  levels = plot_dt[order(score), as.character(TF)]
)]

fwrite(
  plot_dt[, .(
    TF,
    motif_name,
    motif_id,
    score,
    direction,
    pvalue
  )],
  file.path(source_dir, "Figure1E_TOBIAS.tsv"),
  sep = "\t"
)

p <- ggplot(plot_dt, aes(x = score, y = TF, fill = direction)) +
  geom_col(width = 0.8) +
  scale_fill_manual(
    values = c("Activated" = "#BC412B", "Inhibited" = "#577AB2")
  ) +
  labs(
    x = expression(Delta ~ "TFBS Binding Score (Control - IK1)"),
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(fill = NA, color = "black"),
    axis.text = element_text(color = "black"),
    axis.title.x = element_text(face = "bold"),
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(0.25, "cm"),
    legend.title = element_blank()
  )

ggsave(
  file.path(figure_dir, "Figure1E_TOBIAS.pdf"),
  p,
  width = 6,
  height = 4
)

ggsave(
  file.path(figure_dir, "Figure1E_TOBIAS.png"),
  p,
  width = 6,
  height = 4,
  dpi = 300
)
