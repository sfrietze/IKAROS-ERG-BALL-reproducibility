suppressPackageStartupMessages({
  library(tidyverse)
})

# ============================================================
# Raw Ct data
# All available experiments are retained
# ============================================================

qpcr <- tribble(
  ~cell_line, ~experiment, ~condition, ~erg_ct,    ~gapdh_ct,

  # M2: n = 2
  "M2",       "Exp1",      "DMSO",     24.0033333, 17.040,
  "M2",       "Exp1",      "Len10",    24.3900000, 18.330,
  "M2",       "Exp1",      "Pom10",    23.8100000, 18.450,

  "M2",       "Exp2",      "DMSO",     24.0600000, 17.165,
  "M2",       "Exp2",      "Len10",    25.3850000, 19.415,
  "M2",       "Exp2",      "Pom10",    25.6050000, 20.140,

  # ICN1: n = 4
  "ICN1",     "Exp1",      "DMSO",     23.3433333, 17.240,
  "ICN1",     "Exp1",      "Len10",    21.9200000, 16.970,
  "ICN1",     "Exp1",      "Pom10",    22.1033333, 17.910,

  "ICN1",     "Exp2",      "DMSO",     22.9600000, 20.525,
  "ICN1",     "Exp2",      "Len10",    22.0450000, 20.000,
  "ICN1",     "Exp2",      "Pom10",    24.1850000, 21.955,

  "ICN1",     "Exp4",      "DMSO",     22.0550000, 19.675,
  "ICN1",     "Exp4",      "Len10",    21.7900000, 19.355,
  "ICN1",     "Exp4",      "Pom10",    20.3650000, 18.650,

  "ICN1",     "Exp5",      "DMSO",     21.3850000, 18.990,
  "ICN1",     "Exp5",      "Len10",    20.1700000, 18.045,
  "ICN1",     "Exp5",      "Pom10",    20.1200000, 18.410
)

# ============================================================
# Delta Ct, delta-delta Ct, and relative expression
# ============================================================

qpcr <- qpcr %>%
  mutate(
    condition = factor(
      condition,
      levels = c(
        "DMSO",
        "Len10",
        "Pom10"
      ),
      labels = c(
        "DMSO",
        "Len 10 \u00b5M",
        "Pom 10 \u00b5M"
      )
    )
  ) %>%
  group_by(
    cell_line,
    experiment
  ) %>%
  mutate(
    delta_ct = erg_ct - gapdh_ct,
    control_delta_ct = delta_ct[
      condition == "DMSO"
    ],
    delta_delta_ct =
      delta_ct - control_delta_ct,
    relative_expression =
      2^(-delta_delta_ct)
  ) %>%
  ungroup()

print(qpcr)

write_tsv(
  qpcr,
  "Figure2_ERG_RTqPCR_48h_source_data.tsv"
)

# ============================================================
# Mean and SD
# ============================================================

summary_dt <- qpcr %>%
  group_by(
    cell_line,
    condition
  ) %>%
  summarise(
    n = n(),
    mean_expression = mean(
      relative_expression
    ),
    sd_expression = sd(
      relative_expression
    ),
    .groups = "drop"
  )

print(summary_dt)

write_tsv(
  summary_dt,
  "Figure2_ERG_RTqPCR_48h_summary.tsv"
)

# ============================================================
# Paired two-sided t-tests on delta Ct
# ============================================================

run_paired_tests <- function(data) {

  wide_dt <- data %>%
    select(
      cell_line,
      experiment,
      condition,
      delta_ct
    ) %>%
    pivot_wider(
      names_from = condition,
      values_from = delta_ct
    )

  map_dfr(
    c(
      "Len 10 \u00b5M",
      "Pom 10 \u00b5M"
    ),
    function(treatment) {

      test_result <- t.test(
        wide_dt[[treatment]],
        wide_dt[["DMSO"]],
        paired = TRUE,
        alternative = "two.sided"
      )

      tibble(
        cell_line = unique(
          wide_dt$cell_line
        ),
        comparison = paste(
          treatment,
          "vs DMSO"
        ),
        treatment = treatment,
        n = nrow(wide_dt),
        p_value = test_result$p.value
      )
    }
  )
}

stats_dt <- qpcr %>%
  group_split(cell_line) %>%
  map_dfr(run_paired_tests) %>%
  mutate(
    p_label = if_else(
      p_value < 0.001,
      "P < 0.001",
      paste0(
        "P = ",
        formatC(
          p_value,
          format = "f",
          digits = 3
        )
      )
    )
  )

print(stats_dt)

write_tsv(
  stats_dt,
  "Figure2_ERG_RTqPCR_48h_statistics.tsv"
)

# ============================================================
# Plot colors
# ============================================================

condition_colors <- c(
  "DMSO" = "#BDBDBD",
  "Len 10 \u00b5M" = "#808080",
  "Pom 10 \u00b5M" = "#4D4D4D"
)

# ============================================================
# Compact plotting function
# ============================================================

make_qpcr_plot <- function(
    cell_line_name,
    y_breaks,
    y_limit,
    bracket_y,
    bracket_drop,
    label_offset) {

  plot_summary <- summary_dt %>%
    filter(
      cell_line == cell_line_name
    )

  plot_points <- qpcr %>%
    filter(
      cell_line == cell_line_name
    )

  plot_stats <- stats_dt %>%
    filter(
      cell_line == cell_line_name
    ) %>%
    arrange(
      match(
        treatment,
        c(
          "Len 10 \u00b5M",
          "Pom 10 \u00b5M"
        )
      )
    ) %>%
    mutate(
      x_start = 1,
      x_end = c(2, 3),
      y = bracket_y
    )

  ggplot(
    plot_summary,
    aes(
      x = condition,
      y = mean_expression,
      fill = condition
    )
  ) +
    geom_col(
      width = 0.62,
      color = NA
    ) +
    geom_errorbar(
      aes(
        ymin = pmax(
          0,
          mean_expression - sd_expression
        ),
        ymax =
          mean_expression + sd_expression
      ),
      width = 0.15,
      linewidth = 0.5,
      color = "black"
    ) +
    geom_point(
      data = plot_points,
      aes(
        x = condition,
        y = relative_expression
      ),
      inherit.aes = FALSE,
      position = position_jitter(
        width = 0.07,
        height = 0,
        seed = 17
      ),
      shape = 21,
      size = 1.7,
      stroke = 0.45,
      fill = "white",
      color = "black"
    ) +
    geom_segment(
      data = plot_stats,
      aes(
        x = x_start,
        xend = x_end,
        y = y,
        yend = y
      ),
      inherit.aes = FALSE,
      linewidth = 0.4
    ) +
    geom_segment(
      data = plot_stats,
      aes(
        x = x_start,
        xend = x_start,
        y = y,
        yend = y - bracket_drop
      ),
      inherit.aes = FALSE,
      linewidth = 0.4
    ) +
    geom_segment(
      data = plot_stats,
      aes(
        x = x_end,
        xend = x_end,
        y = y,
        yend = y - bracket_drop
      ),
      inherit.aes = FALSE,
      linewidth = 0.4
    ) +
    geom_text(
      data = plot_stats,
      aes(
        x = (x_start + x_end) / 2,
        y = y + label_offset,
        label = p_label
      ),
      inherit.aes = FALSE,
      size = 2.25
    ) +
    scale_fill_manual(
      values = condition_colors
    ) +
    scale_y_continuous(
      limits = c(
        0,
        y_limit
      ),
      breaks = y_breaks,
      expand = expansion(
        mult = c(0, 0)
      )
    ) +
    labs(
      x = NULL,
      y = "Relative expression",
      title = bquote(
        .(cell_line_name) ~ italic(ERG)
      )
    ) +
    theme_classic(
      base_size = 8
    ) +
    theme(
      axis.line = element_line(
        linewidth = 0.55,
        color = "black"
      ),
      axis.ticks = element_line(
        linewidth = 0.45,
        color = "black"
      ),
      axis.ticks.length = grid::unit(
        1.3,
        "mm"
      ),
      axis.text = element_text(
        size = 7,
        color = "black"
      ),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      axis.title.y = element_text(
        size = 8,
        margin = margin(
          r = 3
        )
      ),
      plot.title = element_text(
        size = 9,
        hjust = 0.5,
        margin = margin(
          b = 2
        )
      ),
      plot.margin = margin(
        t = 3,
        r = 4,
        b = 2,
        l = 3
      ),
      legend.position = "none"
    )
}

# ============================================================
# Create plots
# ============================================================

p_m2 <- make_qpcr_plot(
  cell_line_name = "M2",
  y_breaks = 0:4,
  y_limit = 4.25,
  bracket_y = c(
    3.40,
    3.85
  ),
  bracket_drop = 0.07,
  label_offset = 0.07
)

p_icn1 <- make_qpcr_plot(
  cell_line_name = "ICN1",
  y_breaks = 0:4,
  y_limit = 4.35,
  bracket_y = c(
    3.45,
    3.95
  ),
  bracket_drop = 0.07,
  label_offset = 0.07
)

print(p_m2)
print(p_icn1)

# ============================================================
# Save plots
# ============================================================

ggsave(
  "Figure2_RTqPCR_M2_ERG_48h.pdf",
  p_m2,
  width = 1.75,
  height = 2.05,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  "Figure2_RTqPCR_ICN1_ERG_48h.pdf",
  p_icn1,
  width = 1.75,
  height = 2.05,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)
