suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

# ============================================================
# Human bone marrow intracellular flow cytometry
# Four matched donor measurements from Panel2_n1-n4
# ============================================================

flow_dt <- tribble(
  ~donor, ~stage,             ~ERG_MFI, ~IKAROS_MFI,
  "Donor 1", "pre-B I",           3290,        2660,
  "Donor 1", "pre-B II large",     547,        1935,
  "Donor 1", "pre-B II small",     468,        1636,
  "Donor 1", "Immature B",         873,        3195,

  "Donor 2", "pre-B I",           2472,        3568,
  "Donor 2", "pre-B II large",     376,        2804,
  "Donor 2", "pre-B II small",     300,        2103,
  "Donor 2", "Immature B",         648,        4986,

  "Donor 3", "pre-B I",           1620,        1884,
  "Donor 3", "pre-B II large",     376,        1758,
  "Donor 3", "pre-B II small",     263,        1032,
  "Donor 3", "Immature B",         575,        3058,

  "Donor 4", "pre-B I",           3041,        2969,
  "Donor 4", "pre-B II large",     425,        3010,
  "Donor 4", "pre-B II small",     273,        1881,
  "Donor 4", "Immature B",         726,        5191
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

flow_long <- flow_dt %>%
  mutate(
    stage = factor(
      stage,
      levels = stage_levels
    )
  ) %>%
  pivot_longer(
    cols = c(
      ERG_MFI,
      IKAROS_MFI
    ),
    names_to = "protein",
    values_to = "MFI"
  ) %>%
  mutate(
    protein = recode(
      protein,
      ERG_MFI = "ERG",
      IKAROS_MFI = "IKAROS"
    ),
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
  "Figure2J_hBM_ERG_IKAROS_development_source_data.tsv"
)

write_tsv(
  summary_dt,
  "Figure2J_hBM_ERG_IKAROS_development_summary.tsv"
)

write_tsv(
  stats_dt,
  "Figure2J_hBM_ERG_IKAROS_development_statistics.tsv"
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
  "Figure2J_hBM_ERG_development_compact.pdf",
  p_erg,
  width = 1.65,
  height = 1.75,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  "Figure2J_hBM_IKAROS_development_compact.pdf",
  p_ikaros,
  width = 1.65,
  height = 1.75,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  "Figure2J_hBM_ERG_IKAROS_development_combined_compact.pdf",
  p_combined,
  width = 3.25,
  height = 1.75,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)
