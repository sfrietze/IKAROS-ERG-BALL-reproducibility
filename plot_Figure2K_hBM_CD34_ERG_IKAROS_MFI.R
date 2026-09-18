suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

# ============================================================
# Relative MFI values from:
# FlowJo_numbers_for_Fig2.xlsx
# Sheet: ERG_MFI_CD34_witin_19+10+
#
# Four biological replicates, each measured in two stains
# ============================================================

stain_dt <- tribble(
  ~biological_replicate, ~stain, ~ERG_CD34neg, ~ERG_CD34pos, ~IKAROS_CD34neg, ~IKAROS_CD34pos,
  "Rep1", "Stain1", 100, 649, 100, 121,
  "Rep1", "Stain2", 100, 597, 100, 134,

  "Rep2", "Stain1", 135, 933, 136, 108,
  "Rep2", "Stain2", 114, 760, 122, 112,

  "Rep3", "Stain1", 100, 575,  72,  62,
  "Rep3", "Stain2", 100, 511,  64,  65,

  "Rep4", "Stain1",  61, 961, 100, 116,
  "Rep4", "Stain2",  97, 887, 100, 123
) %>%
  mutate(
    stain_id = paste(
      biological_replicate,
      stain,
      sep = "_"
    )
  )

plot_dt <- stain_dt %>%
  pivot_longer(
    cols = c(
      ERG_CD34neg,
      ERG_CD34pos,
      IKAROS_CD34neg,
      IKAROS_CD34pos
    ),
    names_to = c(
      "protein",
      "population"
    ),
    names_pattern = "(ERG|IKAROS)_(CD34neg|CD34pos)",
    values_to = "relative_MFI"
  ) %>%
  mutate(
    population = recode(
      population,
      CD34pos = "CD34+",
      CD34neg = "CD34-"
    ),
    population = factor(
      population,
      levels = c(
        "CD34+",
        "CD34-"
      )
    )
  )

# Average the two stains within each biological replicate
biological_dt <- plot_dt %>%
  group_by(
    biological_replicate,
    protein,
    population
  ) %>%
  summarise(
    relative_MFI = mean(relative_MFI),
    .groups = "drop"
  )

summary_dt <- biological_dt %>%
  group_by(
    protein,
    population
  ) %>%
  summarise(
    n = n(),
    mean_relative_MFI = mean(relative_MFI),
    sd_relative_MFI = sd(relative_MFI),
    .groups = "drop"
  )

# ============================================================
# Paired tests on four biological-replicate averages
# ============================================================

stats_dt <- biological_dt %>%
  pivot_wider(
    names_from = population,
    values_from = relative_MFI
  ) %>%
  group_by(protein) %>%
  group_modify(
    ~ {
      test_result <- t.test(
        .x[["CD34+"]],
        .x[["CD34-"]],
        paired = TRUE,
        alternative = "two.sided"
      )

      tibble(
        test = "Paired two-sided t-test",
        n_biological_replicates = nrow(.x),
        p_value = test_result$p.value
      )
    }
  ) %>%
  ungroup() %>%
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

write_tsv(
  plot_dt,
  "Figure2K_hBM_CD34_ERG_IKAROS_stain_level_source_data.tsv"
)

write_tsv(
  biological_dt,
  "Figure2K_hBM_CD34_ERG_IKAROS_biological_averages.tsv"
)

write_tsv(
  summary_dt,
  "Figure2K_hBM_CD34_ERG_IKAROS_summary.tsv"
)

write_tsv(
  stats_dt,
  "Figure2K_hBM_CD34_ERG_IKAROS_statistics.tsv"
)

# ============================================================
# Plotting function
# ============================================================

make_mfi_plot <- function(
    selected_protein,
    protein_color,
    y_limit,
    y_breaks,
    bracket_y,
    bracket_drop,
    label_y) {

  stain_plot_dt <- plot_dt %>%
    filter(
      protein == selected_protein
    )

  mean_dt <- summary_dt %>%
    filter(
      protein == selected_protein
    )

  p_label <- stats_dt %>%
    filter(
      protein == selected_protein
    ) %>%
    pull(p_label)

  ggplot(
    stain_plot_dt,
    aes(
      x = population,
      y = relative_MFI,
      group = stain_id
    )
  ) +
    geom_line(
      linewidth = 0.4,
      color = "#C0C0C0"
    ) +
    geom_point(
      shape = 16,
      size = 0.9,
      color = "black"
    ) +
    geom_line(
      data = mean_dt,
      aes(
        x = population,
        y = mean_relative_MFI,
        group = 1
      ),
      inherit.aes = FALSE,
      linewidth = 0.7,
      color = protein_color
    ) +
    geom_errorbar(
      data = mean_dt,
      aes(
        x = population,
        ymin = pmax(
          0,
          mean_relative_MFI -
            sd_relative_MFI
        ),
        ymax =
          mean_relative_MFI +
          sd_relative_MFI
      ),
      inherit.aes = FALSE,
      width = 0.12,
      linewidth = 0.45,
      color = protein_color
    ) +
    geom_point(
      data = mean_dt,
      aes(
        x = population,
        y = mean_relative_MFI
      ),
      inherit.aes = FALSE,
      shape = 21,
      size = 2,
      stroke = 0.45,
      fill = protein_color,
      color = "black"
    ) +
    annotate(
      "segment",
      x = 1,
      xend = 2,
      y = bracket_y,
      yend = bracket_y,
      linewidth = 0.4
    ) +
    annotate(
      "segment",
      x = c(1, 2),
      xend = c(1, 2),
      y = bracket_y,
      yend = bracket_y - bracket_drop,
      linewidth = 0.4
    ) +
    annotate(
      "text",
      x = 1.5,
      y = label_y,
      label = p_label,
      size = 2.3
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
      y = "Relative MFI",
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
      axis.text = element_text(
        size = 7,
        color = "black"
      ),
      axis.title.y = element_text(
        size = 7.5,
        margin = margin(r = 2)
      ),
      plot.title = element_text(
        size = 8.5,
        hjust = 0.5,
        margin = margin(b = 1)
      ),
      plot.margin = margin(
        2,
        3,
        2,
        2
      ),
      legend.position = "none"
    )
}

p_erg <- make_mfi_plot(
  selected_protein = "ERG",
  protein_color = "#265D8A",
  y_limit = 1150,
  y_breaks = seq(
    0,
    1000,
    by = 250
  ),
  bracket_y = 1040,
  bracket_drop = 25,
  label_y = 1090
)

p_ikaros <- make_mfi_plot(
  selected_protein = "IKAROS",
  protein_color = "#7B3294",
  y_limit = 175,
  y_breaks = seq(
    0,
    160,
    by = 40
  ),
  bracket_y = 155,
  bracket_drop = 4,
  label_y = 164
)

p_combined <- p_erg + p_ikaros +
  plot_layout(
    ncol = 2
  )

print(plot_dt)
print(biological_dt)
print(summary_dt)
print(stats_dt)
print(p_combined)

ggsave(
  "Figure2K_hBM_CD34_ERG_relative_MFI.pdf",
  p_erg,
  width = 1.45,
  height = 1.65,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  "Figure2K_hBM_CD34_IKAROS_relative_MFI.pdf",
  p_ikaros,
  width = 1.45,
  height = 1.65,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  "Figure2K_hBM_CD34_ERG_IKAROS_relative_MFI_combined.pdf",
  p_combined,
  width = 2.85,
  height = 1.65,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)
