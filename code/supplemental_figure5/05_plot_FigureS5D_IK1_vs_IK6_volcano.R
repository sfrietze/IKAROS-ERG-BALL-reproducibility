suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(readr)
})

project_dir <- normalizePath(
  ".",
  mustWork = TRUE
)

input_file <- file.path(
  project_dir,
  "data",
  "figure4",
  "df_wide.rds"
)

outdir <- file.path(
  project_dir,
  "output",
  "supplemental_figure5"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(input_file))

nominal_p_cutoff <- 0.05
log2fc_cutoff <- 0.58
labels_per_direction <- 8

df <- readRDS(input_file) %>%
  mutate(
    IK1_mean = rowMeans(
      cbind(
        IK1_R1,
        IK1_R2
      ),
      na.rm = TRUE
    ),
    IK6_mean = rowMeans(
      cbind(
        IK6_R1,
        IK6_R2
      ),
      na.rm = TRUE
    ),
    observed_IK1_minus_IK6 = IK1_mean - IK6_mean
  )

required_columns <- c(
  "name",
  "annotation",
  "IK1_vs_IK6_diff",
  "IK1_vs_IK6_p.val",
  "IK1_vs_IK6_p.adj"
)

missing_columns <- setdiff(
  required_columns,
  colnames(df)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}

contrast_correlation <- cor(
  df$IK1_vs_IK6_diff,
  df$observed_IK1_minus_IK6,
  use = "complete.obs"
)

if (!is.finite(contrast_correlation)) {
  stop(
    "Unable to determine IK1_vs_IK6 contrast direction."
  )
}

if (contrast_correlation < 0) {
  df <- df %>%
    mutate(
      IK1_minus_IK6 = -IK1_vs_IK6_diff
    )
} else {
  df <- df %>%
    mutate(
      IK1_minus_IK6 = IK1_vs_IK6_diff
    )
}

df <- df %>%
  mutate(
    nominal_class = case_when(
      IK1_vs_IK6_p.val < nominal_p_cutoff &
        IK1_minus_IK6 > log2fc_cutoff ~
        "Higher in IK1",

      IK1_vs_IK6_p.val < nominal_p_cutoff &
        IK1_minus_IK6 < -log2fc_cutoff ~
        "Higher in IK6",

      TRUE ~
        "Not nominally differential"
    ),

    minus_log10_p = -log10(
      pmax(
        IK1_vs_IK6_p.val,
        .Machine$double.xmin
      )
    ),

    fdr_significant =
      IK1_vs_IK6_p.adj < 0.05 &
      abs(IK1_minus_IK6) > log2fc_cutoff
  )

message(
  "Contrast correlation with observed IK1 - IK6 means: ",
  round(
    contrast_correlation,
    3
  )
)

message(
  "FDR-significant proteins: ",
  sum(
    df$fdr_significant,
    na.rm = TRUE
  )
)

print(
  table(
    df$nominal_class,
    useNA = "ifany"
  )
)

top_ik1 <- df %>%
  filter(
    nominal_class == "Higher in IK1"
  ) %>%
  arrange(
    IK1_vs_IK6_p.val,
    desc(
      abs(
        IK1_minus_IK6
      )
    )
  ) %>%
  slice_head(
    n = labels_per_direction
  )

top_ik6 <- df %>%
  filter(
    nominal_class == "Higher in IK6"
  ) %>%
  arrange(
    IK1_vs_IK6_p.val,
    desc(
      abs(
        IK1_minus_IK6
      )
    )
  ) %>%
  slice_head(
    n = labels_per_direction
  )

label_df <- bind_rows(
  top_ik1,
  top_ik6,
  df %>%
    filter(
      name == "ERG"
    )
) %>%
  distinct(
    name,
    .keep_all = TRUE
  )

plot_colors <- c(
  "Higher in IK1" = "#1F4E79",
  "Higher in IK6" = "#B2182B",
  "Not nominally differential" = "grey80"
)

p <- ggplot(
  df,
  aes(
    x = IK1_minus_IK6,
    y = minus_log10_p
  )
) +
  geom_vline(
    xintercept = c(
      -log2fc_cutoff,
      log2fc_cutoff
    ),
    linetype = "dashed",
    color = "grey55",
    linewidth = 0.45
  ) +
  geom_hline(
    yintercept = -log10(
      nominal_p_cutoff
    ),
    linetype = "dashed",
    color = "grey55",
    linewidth = 0.45
  ) +
  geom_point(
    aes(
      color = nominal_class
    ),
    size = 2,
    alpha = 0.85
  ) +
  geom_point(
    data = df %>%
      filter(
        name == "ERG"
      ),
    shape = 21,
    fill = "#FFD92F",
    color = "black",
    size = 3.2,
    stroke = 0.7
  ) +
  geom_text_repel(
    data = label_df,
    aes(
      label = name
    ),
    size = 3,
    box.padding = 0.35,
    point.padding = 0.2,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 123
  ) +
  scale_color_manual(
    values = plot_colors,
    breaks = c(
      "Higher in IK1",
      "Higher in IK6",
      "Not nominally differential"
    )
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.title = element_blank(),
    legend.position = "right",
    plot.title = element_blank()
  ) +
  labs(
    x = expression(
      "IK1 - IK6 mean intensity difference"
    ),
    y = expression(
      -log[10](
        "nominal P-value"
      )
    )
  )

ggsave(
  filename = file.path(
    outdir,
    "FigureS5D_IK1_vs_IK6_volcano.pdf"
  ),
  plot = p,
  width = 6.4,
  height = 5.2,
  units = "in",
  device = cairo_pdf
)

ggsave(
  filename = file.path(
    outdir,
    "FigureS5D_IK1_vs_IK6_volcano.png"
  ),
  plot = p,
  width = 6.4,
  height = 5.2,
  units = "in",
  dpi = 600
)

source_df <- df %>%
  transmute(
    Protein = name,
    Annotation = annotation,
    IK1_mean,
    IK6_mean,
    IK1_minus_IK6,
    Nominal_P_value = IK1_vs_IK6_p.val,
    Adjusted_P_value = IK1_vs_IK6_p.adj,
    Nominal_class = nominal_class,
    FDR_significant = fdr_significant
  ) %>%
  arrange(
    Nominal_P_value,
    desc(
      abs(
        IK1_minus_IK6
      )
    )
  )

write_tsv(
  source_df,
  file.path(
    source_dir,
    "FigureS5D_IK1_vs_IK6_volcano_source_data.tsv"
  )
)

erg_result <- source_df %>%
  filter(
    Protein == "ERG"
  )

write_tsv(
  erg_result,
  file.path(
    source_dir,
    "FigureS5D_ERG_IK1_vs_IK6_result.tsv"
  )
)

saveRDS(
  list(
    data = df,
    source_data = source_df,
    labels = label_df,
    plot = p,
    contrast_correlation = contrast_correlation,
    nominal_p_cutoff = nominal_p_cutoff,
    log2fc_cutoff = log2fc_cutoff
  ),
  file.path(
    outdir,
    "FigureS5D_IK1_vs_IK6_volcano_objects.rds"
  )
)

message(
  "Figure written to: ",
  file.path(
    outdir,
    "FigureS5D_IK1_vs_IK6_volcano.pdf"
  )
)
