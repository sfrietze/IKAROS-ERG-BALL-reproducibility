suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(readr)
})

project_dir <- normalizePath(".", mustWork = TRUE)

outdir <- file.path(
  project_dir,
  "output",
  "figure6"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

input_file <- file.path(
  source_dir,
  "Figure6B_histone_TF_overlap_stacked.tsv"
)

if (!file.exists(input_file)) {
  stop(
    "Missing source table: ",
    input_file,
    "\nRun 02_plot_Figure6B_histone_TF_overlap_stacked.R first."
  )
}

plot_dt <- as.data.table(
  read_tsv(
    input_file,
    show_col_types = FALSE
  )
)

mark_levels <- c(
  "H3K27ac",
  "H3K27me3",
  "H3K9me3",
  "H3K4me1",
  "H3K4me3"
)

binding_levels <- c(
  "IKAROS only",
  "ERG only",
  "ERG + IKAROS"
)

# Remove unbound regions from the displayed stacks.
# Percentages retain all differential regions as the denominator.
bound_dt <- plot_dt[
  binding_group %in% binding_levels
]

bound_dt[
  ,
  mark := factor(
    mark,
    levels = rev(mark_levels)
  )
]

bound_dt[
  ,
  direction_label := factor(
    direction_label,
    levels = c("Loss", "Gain")
  )
]

bound_dt[
  ,
  binding_group := factor(
    binding_group,
    levels = binding_levels
  )
]

# Label readable segments only
bound_dt[
  ,
  segment_label := fifelse(
    percent >= 3,
    sprintf("%.1f%%", percent),
    ""
  )
]

# Total percentage bound by either factor
bound_summary <- bound_dt[
  ,
  .(
    bound_percent = sum(percent),
    bound_n = sum(N)
  ),
  by = .(
    mark,
    direction_label
  )
]

bound_summary[
  ,
  end_label := sprintf(
    "%.1f%%",
    bound_percent
  )
]

# Use the same 0-40% scale for Loss and Gain

p_bound <- ggplot(
  bound_dt,
  aes(
    x = percent,
    y = mark,
    fill = binding_group
  )
) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.3,
    position = position_stack(
      reverse = TRUE
    )
  ) +
  geom_text(
    aes(
      label = segment_label
    ),
    position = position_stack(
      vjust = 0.5,
      reverse = TRUE
    ),
    size = 3.1,
    color = "black"
  ) +
  geom_text(
    data = bound_summary,
    aes(
      x = bound_percent + 0.7,
      y = mark,
      label = end_label
    ),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.2
  ) +
  facet_wrap(~direction_label, nrow = 1, scales = "free_x") +
  scale_fill_manual(
    values = c(
      "IKAROS only" = "#4575b4",
      "ERG only" = "#d73027",
      "ERG + IKAROS" = "#7b3294"
    ),
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = scales::breaks_width(10),
    expand = expansion(mult = c(0, 0.14))
  ) +
  labs(
    x = "% of differential regions",
    y = NULL,
    fill = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    axis.text = element_text(
      color = "black"
    ),
    axis.line = element_line(
      color = "black"
    ),
    axis.ticks = element_line(
      color = "black"
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    panel.spacing.x = unit(
      0.7,
      "cm"
    ),
    legend.position = "bottom",
    legend.key.size = unit(
      0.45,
      "cm"
    ),
    plot.margin = margin(
      8,
      12,
      8,
      8
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure6B_bound_histone_TF_overlap_inset.pdf"
  ),
  p_bound,
  width = 7.5,
  height = 4.0,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure6B_bound_histone_TF_overlap_inset.png"
  ),
  p_bound,
  width = 7.5,
  height = 4.0,
  units = "in",
  dpi = 600,
  bg = "white"
)

write_tsv(
  as.data.frame(bound_dt),
  file.path(
    source_dir,
    "Figure6B_bound_histone_TF_overlap_inset.tsv"
  )
)

print(bound_summary)

message(
  "Wrote bound-overlap inset to: ",
  file.path(
    outdir,
    "Figure6B_bound_histone_TF_overlap_inset.pdf"
  )
)
