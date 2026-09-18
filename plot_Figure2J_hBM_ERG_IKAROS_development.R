suppressPackageStartupMessages({
  library(tidyverse)
})

# Four donor/stain measurements from Panel2 in:
# FlowJo_numbers_for_Fig2.xlsx
# Sheet: ERG_Ikaros_B_cell_Dev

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
) %>%
  mutate(
    stage = factor(
      stage,
      levels = c(
        "pre-B I",
        "pre-B II large",
        "pre-B II small",
        "Immature B"
      )
    )
  )

flow_long <- flow_dt %>%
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
    )
  )

summary_dt <- flow_long %>%
  group_by(
    protein,
    stage
  ) %>%
  summarise(
    n = n(),
    mean_MFI = mean(MFI),
    sd_MFI = sd(MFI),
    .groups = "drop"
  )

write_tsv(
  flow_long,
  "Figure2J_hBM_ERG_IKAROS_development_source_data.tsv"
)

write_tsv(
  summary_dt,
  "Figure2J_hBM_ERG_IKAROS_development_summary.tsv"
)

make_plot <- function(
    selected_protein,
    protein_color,
    y_limit,
    y_breaks) {

  individual_dt <- flow_long %>%
    filter(
      protein == selected_protein
    )

  mean_dt <- summary_dt %>%
    filter(
      protein == selected_protein
    )

  ggplot(
    individual_dt,
    aes(
      x = stage,
      y = MFI,
      group = donor
    )
  ) +
    geom_point(
      position = position_jitter(
        width = 0.06,
        height = 0,
        seed = 12
      ),
      shape = 16,
      size = 1.2,
      alpha = 0.65,
      color = "#777777"
    ) +
    geom_line(
      data = mean_dt,
      aes(
        x = stage,
        y = mean_MFI,
        group = 1
      ),
      inherit.aes = FALSE,
      linewidth = 0.8,
      color = protein_color
    ) +
    geom_errorbar(
      data = mean_dt,
      aes(
        x = stage,
        ymin = pmax(
          0,
          mean_MFI - sd_MFI
        ),
        ymax = mean_MFI + sd_MFI
      ),
      inherit.aes = FALSE,
      width = 0.12,
      linewidth = 0.5,
      color = protein_color
    ) +
    geom_point(
      data = mean_dt,
      aes(
        x = stage,
        y = mean_MFI
      ),
      inherit.aes = FALSE,
      shape = 21,
      size = 2.5,
      stroke = 0.55,
      fill = protein_color,
      color = "black"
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
      y = paste(
        selected_protein,
        "MFI"
      ),
      title = selected_protein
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
      axis.text = element_text(
        size = 7,
        color = "black"
      ),
      axis.text.x = element_text(
        angle = 35,
        hjust = 1,
        vjust = 1
      ),
      axis.title.y = element_text(
        size = 8,
        margin = margin(r = 3)
      ),
      plot.title = element_text(
        size = 9,
        hjust = 0.5,
        margin = margin(b = 2)
      ),
      plot.margin = margin(
        3,
        4,
        2,
        3
      ),
      legend.position = "none"
    )
}

p_erg <- make_plot(
  selected_protein = "ERG",
  protein_color = "#2C7FB8",
  y_limit = 4000,
  y_breaks = seq(
    0,
    4000,
    1000
  )
)

p_ikaros <- make_plot(
  selected_protein = "IKAROS",
  protein_color = "#7B3294",
  y_limit = 6000,
  y_breaks = seq(
    0,
    6000,
    1000
  )
)

print(flow_long)
print(summary_dt)
print(p_erg)
print(p_ikaros)

ggsave(
  "Figure2J_hBM_ERG_development.pdf",
  p_erg,
  width = 2.25,
  height = 2.25,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  "Figure2J_hBM_IKAROS_development.pdf",
  p_ikaros,
  width = 2.25,
  height = 2.25,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)
