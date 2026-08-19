suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(readr)
})

project_dir <- normalizePath(".", mustWork = TRUE)

input_file <- file.path(
  project_dir,
  "data",
  "figure4",
  "df_wide.rds"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure4"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(input_file))

df <- readRDS(input_file)

required_cols <- c(
  "name",
  "IK1_R1",
  "IK1_R2",
  "IK6_R1",
  "IK6_R2",
  "annotation"
)

missing_cols <- setdiff(
  required_cols,
  colnames(df)
)

if (length(missing_cols) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

# Replicate intensities in df_wide are already on the log2 scale.
# Do not log-transform them again.
plot_df <- df %>%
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
    Annotation = case_when(
      annotation == "Chromatin" ~ "Chromatin",
      annotation == "TF" ~ "TF",
      TRUE ~ "Other"
    )
  ) %>%
  filter(
    is.finite(IK1_mean),
    is.finite(IK6_mean)
  )

message("Proteins plotted: ", nrow(plot_df))

print(
  table(
    plot_df$Annotation,
    useNA = "ifany"
  )
)

# Labels used for the manuscript Figure 4A.
label_proteins <- c(
  "CHD4",
  "SNRPB",
  "NPM1",
  "GATAD2B",
  "NUDT5",
  "SAFB",
  "MTA1",
  "BRCC3",
  "MKI67",
  "RBM14",
  "SMARCA4",
  "PHB",
  "HDAC1",
  "SIN3A",
  "HMGB2",
  "PKN1",
  "WDR70",
  "DNMT1"
)

label_df <- plot_df %>%
  filter(
    name %in% label_proteins
  )

annotation_colors <- c(
  "Other" = "grey78",
  "Chromatin" = "#E78AC3",
  "TF" = "#66A61E"
)

# Use identical limits on both axes so the y=x line is meaningful.
axis_min <- floor(
  min(
    c(
      plot_df$IK1_mean,
      plot_df$IK6_mean
    ),
    na.rm = TRUE
  )
)

axis_max <- ceiling(
  max(
    c(
      plot_df$IK1_mean,
      plot_df$IK6_mean
    ),
    na.rm = TRUE
  )
)

p <- ggplot(
  plot_df,
  aes(
    x = IK1_mean,
    y = IK6_mean
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.55
  ) +
  geom_point(
    data = plot_df %>%
      filter(
        Annotation == "Other"
      ),
    aes(
      color = Annotation
    ),
    size = 2.1,
    alpha = 0.65
  ) +
  geom_point(
    data = plot_df %>%
      filter(
        Annotation != "Other"
      ),
    aes(
      color = Annotation
    ),
    size = 2.5,
    alpha = 0.9
  ) +
  geom_text_repel(
    data = label_df,
  color = "black",
    aes(
      label = name,
      color = Annotation
    ),
    size = 3.1,
    box.padding = 0.35,
    point.padding = 0.2,
    min.segment.length = 0,
    segment.color = "grey55",
    segment.linewidth = 0.35,
    max.overlaps = Inf,
    seed = 123,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = annotation_colors,
    breaks = c(
      "Chromatin",
      "TF",
      "Other"
    )
  ) +
  scale_x_continuous(
    limits = c(
      axis_min,
      axis_max
    ),
    breaks = scales::pretty_breaks(n = 6)
  ) +
  scale_y_continuous(
    limits = c(
      axis_min,
      axis_max
    ),
    breaks = scales::pretty_breaks(n = 6)
  ) +
  coord_fixed(
    ratio = 1
  ) +
  labs(
    x = "TurboID-IKZF1 mean intensity (log2)",
    y = "TurboID-IKZF6 mean intensity (log2)",
    color = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "right",
    legend.text = element_text(
      size = 10
    ),
    axis.title = element_text(
      size = 12
    ),
    axis.text = element_text(
      size = 10,
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 0.6
    ),
    axis.ticks = element_line(
      linewidth = 0.6
    )
  )

ggsave(
  filename = file.path(
    outdir,
    "Figure4A_TurboID_IK1_IK6_scatter.pdf"
  ),
  plot = p,
  width = 6.2,
  height = 5.6,
  units = "in",
  device = cairo_pdf
)

ggsave(
  filename = file.path(
    outdir,
    "Figure4A_TurboID_IK1_IK6_scatter.png"
  ),
  plot = p,
  width = 6.2,
  height = 5.6,
  units = "in",
  dpi = 600
)

write_tsv(
  plot_df %>%
    transmute(
      Protein = name,
      Annotation,
      IK1_R1,
      IK1_R2,
      IK6_R1,
      IK6_R2,
      IK1_mean,
      IK6_mean
    ),
  file.path(
    source_dir,
    "Figure4A_TurboID_IK1_IK6_scatter.tsv"
  )
)

message(
  "Figure written to: ",
  file.path(
    outdir,
    "Figure4A_TurboID_IK1_IK6_scatter.pdf"
  )
)
