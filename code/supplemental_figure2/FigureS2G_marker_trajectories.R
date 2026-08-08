suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

healthy_expr_file <- "data/figure2/healthy_bcell/healthy_bcell_normalized_expression.tsv.gz"
healthy_meta_file <- "data/figure2/healthy_bcell/healthy_bcell_sample_metadata.tsv"
ik_expr_file <- "data/rna/induction_normalized_counts.tsv.gz"
ik_meta_file <- "data/rna/sample_metadata.tsv"

figure_dir <- "output/supplemental_figure2/figures"
source_dir <- "output/supplemental_figure2/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

healthy <- fread(healthy_expr_file)
healthy_meta <- fread(healthy_meta_file)

ik <- fread(ik_expr_file)
ik_meta <- fread(ik_meta_file)

genes <- c(
  "CD34", "SPIB", "CD19",
  "FLT3", "EBF1", "CD22",
  "SPN", "VPREB1", "MS4A1",
  "MME", "IGLL1", "IGHM"
)

gene_titles <- c(
  CD34 = "CD34",
  SPIB = "SPIB",
  CD19 = "CD19",
  FLT3 = "FLT3 (CD135)",
  EBF1 = "EBF1",
  CD22 = "CD22",
  SPN = "SPN (CD43)",
  VPREB1 = "VPREB1",
  MS4A1 = "MS4A1 (CD20)",
  MME = "MME (CD10)",
  IGLL1 = "IGLL1",
  IGHM = "IGHM"
)

stage_levels <- c(
  "proB",
  "preBI",
  "preBIIL",
  "preBIIS"
)

stage_labels <- c(
  "proB",
  "preBI",
  "preBII-L",
  "preBII-S"
)

healthy_long <- melt(
  healthy[Gene %in% genes],
  id.vars = "Gene",
  measure.vars = healthy_meta$sample,
  variable.name = "sample",
  value.name = "normalized_count"
)

healthy_long <- merge(
  healthy_long,
  healthy_meta,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

healthy_long[
  ,
  stage := factor(
    category,
    levels = stage_levels,
    labels = stage_labels
  )
]

healthy_long[
  ,
  log2_expression := log2(normalized_count + 1)
]

healthy_summary <- healthy_long[
  ,
  .(
    mean = mean(log2_expression),
    SEM = sd(log2_expression) / sqrt(.N),
    n = .N
  ),
  by = .(Gene, stage)
]

ik_long <- melt(
  ik[Gene %in% genes],
  id.vars = c("GeneID", "Gene"),
  measure.vars = ik_meta$sample,
  variable.name = "sample",
  value.name = "normalized_count"
)

ik_long <- merge(
  ik_long,
  ik_meta,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

ik_long[
  ,
  condition := factor(
    condition,
    levels = c("CON", "IK1")
  )
]

ik_long[
  ,
  cell_line := factor(
    cell_line,
    levels = c("MXP5", "PDX2")
  )
]

ik_long[
  ,
  log2_expression := log2(normalized_count + 1)
]

ik_summary <- ik_long[
  ,
  .(
    mean = mean(log2_expression),
    SEM = sd(log2_expression) / sqrt(.N),
    n = .N
  ),
  by = .(Gene, cell_line, condition)
]

fwrite(
  healthy_long,
  file.path(
    source_dir,
    "FigureS2G_marker_trajectories_healthy_sample_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  healthy_summary,
  file.path(
    source_dir,
    "FigureS2G_marker_trajectories_healthy_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  ik_long,
  file.path(
    source_dir,
    "FigureS2G_marker_trajectories_induction_sample_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  ik_summary,
  file.path(
    source_dir,
    "FigureS2G_marker_trajectories_induction_summary.tsv"
  ),
  sep = "\t"
)

cell_line_shapes <- c(
  MXP5 = 16,
  PDX2 = 17
)

cell_line_fills <- c(
  MXP5 = "#1F4E79",
  PDX2 = "#80C7E8"
)

make_healthy_plot <- function(gene, show_y = FALSE, y_limits = NULL) {
  d <- healthy_summary[Gene == gene]

  ggplot(
    d,
    aes(
      x = stage,
      y = mean,
      group = 1
    )
  ) +
    geom_ribbon(
      aes(
        ymin = mean - SEM,
        ymax = mean + SEM
      ),
      fill = "#DCE6F2",
      alpha = 0.8
    ) +
    geom_line(
      color = "black",
      linewidth = 0.85
    ) +
    geom_point(
      color = "#1F4E79",
      size = 2.1
    ) +
    labs(
      title = gene_titles[[gene]],
      subtitle = "Normal B-cell development",
      x = NULL,
      y = if (show_y) "log2(normalized counts + 1)" else NULL
    ) +
    coord_cartesian(ylim = y_limits) +
    theme_classic(base_size = 8.5) +
    theme(
      plot.title = element_text(
        face = "italic",
        hjust = 0.5,
        size = 10
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 7.5
      ),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )
}

make_induction_plot <- function(gene, y_limits = NULL) {
d <- copy(ik_summary[Gene == gene])

d[
  ,
  xpos := fifelse(
    cell_line == "MXP5",
    fifelse(condition == "CON", 1, 2),
    fifelse(condition == "CON", 3.2, 4.2)
  )
]

ggplot(
  d,
  aes(
    x = xpos,
    y = mean,
    group = cell_line
  )
) +
geom_line(
  color = "black",
  linewidth = 0.85
) +
geom_point(
  aes(
    color = cell_line,
    shape = cell_line
  ),
  size = 2.3
) +
scale_x_continuous(
  breaks = c(1, 2, 3.2, 4.2),
  labels = c("CON", "IK1", "CON", "IK1"),
  expand = expansion(mult = c(0.08, 0.08))
) +
scale_shape_manual(
  values = cell_line_shapes
) +
scale_color_manual(
  values = cell_line_fills
) +
annotate(
  "text",
  x = 1.5,
  y = Inf,
  label = "MXP5",
  vjust = 1.3,
  size = 2.6
) +
annotate(
  "text",
  x = 3.7,
  y = Inf,
  label = "PDX2",
  vjust = 1.3,
  size = 2.6
) +
labs(
  subtitle = "IK1 induction",
  x = NULL,
  y = NULL
) +
coord_cartesian(ylim = y_limits) +
theme_classic(base_size = 8.5) +
theme(
  plot.subtitle = element_text(
    hjust = 0.5,
    size = 7.5
  ),
  legend.position = "none",
  axis.text.x = element_text(
    angle = 45,
    hjust = 1
  )
)
}

gene_blocks <- list()

for (i in seq_along(genes)) {
  g <- genes[i]

  h <- healthy_summary[Gene == g]
  k <- ik_summary[Gene == g]

  ymin <- min(
    c(h$mean - h$SEM, k$mean - k$SEM),
    na.rm = TRUE
  )
  ymax <- max(
    c(h$mean + h$SEM, k$mean + k$SEM),
    na.rm = TRUE
  )

  pad <- 0.08 * (ymax - ymin)
  y_limits <- c(ymin - pad, ymax + pad)

  ph <- make_healthy_plot(
    g,
    show_y = ((i - 1) %% 3 == 0),
    y_limits = y_limits
  )

  pi <- make_induction_plot(
    g,
    y_limits = y_limits
  )

  gene_blocks[[g]] <- wrap_plots(
    list(ph, pi),
    ncol = 2,
    widths = c(1, 1)
  )
}

composite <- wrap_plots(
  gene_blocks,
  ncol = 3
)

ggsave(
  file.path(
    figure_dir,
    "FigureS2G_marker_trajectories.pdf"
  ),
  composite,
  width = 11.5,
  height = 13.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "FigureS2G_marker_trajectories.png"
  ),
  composite,
  width = 11.5,
  height = 13.5,
  dpi = 300,
  bg = "white"
)

message("Wrote Figure S2G composite.")
