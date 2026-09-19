suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

# ============================================================
# Human bone marrow intracellular flow cytometry
# Four matched donor measurements from Panel2_n1-n4
# ============================================================

flow_long <- readr::read_tsv(
  "data/figure2/flow/Figure2J_hBM_ERG_IKAROS_development.tsv",
  show_col_types = FALSE
)

stage_levels <- c(
  "pre-B I",
  "pre-B II large",
  "pre-B II small",
  "Immature B"
)

stage_labels <- c(
  "pre-B I",
  "pre-B II L",
  "pre-B II S",
  "Immature B"
)

flow_long <- flow_long %>%
  mutate(
    stage = factor(stage, levels = stage_levels),
    stage_number = as.numeric(stage)
  )
summary_dt <- flow_long %>%
  group_by(
    protein,
    stage,
    stage_number
  ) %>%
  summarise(
    n = n(),
    mean_MFI = mean(MFI),
    sd_MFI = sd(MFI),
    ribbon_low = pmax(
      0,
      mean_MFI - sd_MFI
    ),
    ribbon_high =
      mean_MFI + sd_MFI,
    .groups = "drop"
  )

# ============================================================
# Overall repeated-measures tests
# ============================================================

stats_dt <- flow_long %>%
  group_by(protein) %>%
  group_modify(
    ~ {
      wide_dt <- .x %>%
        select(
          donor,
          stage,
          MFI
        ) %>%
        pivot_wider(
          names_from = stage,
          values_from = MFI
        )

      test_result <- friedman.test(
        as.matrix(
          wide_dt[
            ,
            -1,
            drop = FALSE
          ]
        )
      )

      tibble(
        test = "Friedman test",
        n_donors = nrow(wide_dt),
        statistic = unname(
          test_result$statistic
        ),
        df = unname(
          test_result$parameter
        ),
        p_value = test_result$p.value
      )
    }
  ) %>%
  ungroup()

write_tsv(
  flow_long,
  "output/figure2/source_data/Figure2J_hBM_ERG_IKAROS_development_source_data.tsv"
)

write_tsv(
  summary_dt,
  "output/figure2/source_data/Figure2J_hBM_ERG_IKAROS_development_summary.tsv"
)

write_tsv(
  stats_dt,
  "output/figure2/source_data/Figure2J_hBM_ERG_IKAROS_development_statistics.tsv"
)

# ============================================================
# Compact plotting function
# ============================================================

make_plot <- function(
    selected_protein,
    protein_color,
    y_limit,
    y_breaks,
    show_y_title = TRUE) {

  individual_dt <- flow_long %>%
    filter(
      protein == selected_protein
    )

  mean_dt <- summary_dt %>%
    filter(
      protein == selected_protein
    )

  y_title <- if (
    show_y_title
  ) {
    paste0(
      selected_protein,
      " MFI"
    )
  } else {
    NULL
  }

  ggplot() +
    geom_ribbon(
      data = mean_dt,
      aes(
        x = stage_number,
        ymin = ribbon_low,
        ymax = ribbon_high
      ),
      fill = protein_color,
      alpha = 0.16
    ) +
    geom_line(
      data = mean_dt,
      aes(
        x = stage_number,
        y = mean_MFI
      ),
      linewidth = 0.7,
      color = protein_color
    ) +
    geom_point(
      data = mean_dt,
      aes(
        x = stage_number,
        y = mean_MFI
      ),
      shape = 21,
      size = 1.9,
      stroke = 0.45,
      fill = protein_color,
      color = "black"
    ) +
    geom_point(
      data = individual_dt,
      aes(
        x = stage_number,
        y = MFI
      ),
      position = position_jitter(
        width = 0.07,
        height = 0,
        seed = 12
      ),
      shape = 16,
      size = 0.8,
      color = "black"
    ) +
    scale_x_continuous(
      breaks = 1:4,
      labels = stage_labels,
      limits = c(
        0.8,
        4.2
      ),
      expand = expansion(
        mult = c(0, 0)
      )
    ) +
    scale_y_continuous(
      limits = c(
        0,
        y_limit
      ),
      breaks = y_breaks,
      expand = expansion(
        mult = c(0, 0.02)
      )
    ) +
    labs(
      x = NULL,
      y = y_title,
      title = selected_protein
    ) +
    theme_classic(
      base_size = 8
    ) +
    theme(
      axis.line = element_line(
        linewidth = 0.5,
        color = "black"
      ),
      axis.ticks = element_line(
        linewidth = 0.4,
        color = "black"
      ),
      axis.ticks.length = grid::unit(
        1.2,
        "mm"
      ),
      axis.text = element_text(
        size = 6.5,
        color = "black"
      ),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      axis.title.y = element_text(
        size = 7.5,
        margin = margin(
          r = 2
        )
      ),
      plot.title = element_text(
        size = 8.5,
        hjust = 0.5,
        margin = margin(
          b = 1
        )
      ),
      plot.margin = margin(
        t = 2,
        r = 3,
        b = 2,
        l = 2
      ),
      legend.position = "none"
    )
}

# ============================================================
# Individual plots
# ============================================================

p_erg <- make_plot(
  selected_protein = "ERG",
  protein_color = "#265D8A",
  y_limit = 4000,
  y_breaks = seq(
    0,
    4000,
    by = 1000
  )
)

p_ikaros <- make_plot(
  selected_protein = "IKAROS",
  protein_color = "#7B3294",
  y_limit = 6000,
  y_breaks = seq(
    0,
    6000,
    by = 2000
  )
)

# Side-by-side combined plot; separate y-axis scales are retained
p_combined <- p_erg + p_ikaros +
  plot_layout(
    ncol = 2
  )

print(flow_long)
print(summary_dt)
print(stats_dt)
print(p_erg)
print(p_ikaros)
print(p_combined)

# ============================================================
# Illustrator-ready PDFs
# ============================================================

ggsave(
  "output/figure2/figures/Figure2J_hBM_ERG_development_compact.pdf",
  p_erg,
  width = 1.65,
  height = 1.75,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  "output/figure2/figures/Figure2J_hBM_IKAROS_development_compact.pdf",
  p_ikaros,
  width = 1.65,
  height = 1.75,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  "output/figure2/figures/Figure2J_hBM_ERG_IKAROS_development_combined_compact.pdf",
  p_combined,
  width = 3.25,
  height = 1.75,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)
