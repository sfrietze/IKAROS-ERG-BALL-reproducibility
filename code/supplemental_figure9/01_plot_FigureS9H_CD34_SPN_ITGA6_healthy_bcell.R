suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

expr_file <- "data/figure2/healthy_bcell/healthy_bcell_normalized_expression.tsv.gz"
meta_file <- "data/figure2/healthy_bcell/healthy_bcell_sample_metadata.tsv"

figure_dir <- "output/supplemental_figure9/figures"
source_dir <- "output/supplemental_figure9/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

expr <- fread(expr_file)
meta <- fread(meta_file)

required_meta <- c("sample", "category", "replicate")

if (!all(required_meta %in% names(meta))) {
  stop("Metadata must contain: sample, category, replicate")
}

missing_samples <- setdiff(meta$sample, names(expr))

if (length(missing_samples) > 0) {
  stop(
    "Samples absent from expression matrix: ",
    paste(missing_samples, collapse = ", ")
  )
}

genes <- c("CD34", "SPN", "ITGA6")

d <- melt(
  expr[Gene %in% genes],
  id.vars = "Gene",
  measure.vars = meta$sample,
  variable.name = "sample",
  value.name = "normalized_count"
)

d <- merge(
  d,
  meta,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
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

d[
  ,
  stage := factor(
    category,
    levels = stage_levels,
    labels = stage_labels
  )
]

d[
  ,
  log2_expression := log2(normalized_count + 1)
]

summary_data <- d[
  ,
  .(
    mean = mean(log2_expression),
    SEM = sd(log2_expression) / sqrt(.N),
    n = .N
  ),
  by = .(Gene, stage)
]

fwrite(
  d,
  file.path(
    source_dir,
    "FigureS9H_CD34_SPN_ITGA6_healthy_bcell_sample_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_data,
  file.path(
    source_dir,
    "FigureS9H_CD34_SPN_ITGA6_healthy_bcell_source_data.tsv"
  ),
  sep = "\t"
)

plot_color <- "#1F4E79"

for (g in genes) {

  pd <- summary_data[Gene == g]

  p_gene <- ggplot(
    pd,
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
      fill = plot_color,
      alpha = 0.18
    ) +
    geom_line(
      color = plot_color,
      linewidth = 0.9
    ) +
    geom_point(
      color = plot_color,
      size = 2.8
    ) +
    labs(
      title = g,
      x = NULL,
      y = "log2(normalized counts + 1)"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        face = "italic",
        hjust = 0.5,
        size = 12
      ),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )

  ggsave(
    file.path(
      figure_dir,
      paste0(
        "FigureS9H_",
        g,
        "_healthy_bcell.pdf"
      )
    ),
    p_gene,
    width = 3.2,
    height = 3.6,
    device = cairo_pdf
  )

  ggsave(
    file.path(
      figure_dir,
      paste0(
        "FigureS9H_",
        g,
        "_healthy_bcell.png"
      )
    ),
    p_gene,
    width = 3.2,
    height = 3.6,
    dpi = 600,
    bg = "white"
  )
}

cat("\nCreated healthy B-cell plots for:\n")
print(genes)
