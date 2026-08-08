suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

expr_file <- "data/figure2/healthy_bcell/healthy_bcell_normalized_expression.tsv.gz"
meta_file <- "data/figure2/healthy_bcell/healthy_bcell_sample_metadata.tsv"

figure_dir <- "output/figure2/figures"
source_dir <- "output/figure2/source_data"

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

genes <- c("ERG", "IKZF1")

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
    "Figure2I_ERG_IKZF1_expression_sample_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_data,
  file.path(
    source_dir,
    "Figure2I_ERG_IKZF1_expression_source_data.tsv"
  ),
  sep = "\t"
)

gene_colors <- c(
  IKZF1 = "#7A3E9D",
  ERG = "#1F4E79"
)

p <- ggplot(
  summary_data,
  aes(
    x = stage,
    y = mean,
    group = Gene,
    color = Gene,
    fill = Gene
  )
) +
  geom_ribbon(
    aes(
      ymin = mean - SEM,
      ymax = mean + SEM
    ),
    alpha = 0.16,
    color = NA
  ) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.7) +
  scale_color_manual(values = gene_colors) +
  scale_fill_manual(values = gene_colors) +
  labs(
    x = NULL,
    y = "log2(normalized counts + 1)",
    color = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "top"
  )

ggsave(
  file.path(
    figure_dir,
    "Figure2I_ERG_IKZF1_expression.pdf"
  ),
  p,
  width = 3.2,
  height = 4.0,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure2I_ERG_IKZF1_expression.png"
  ),
  p,
  width = 3.2,
  height = 4.0,
  dpi = 400,
  bg = "white"
)

print(summary_data)
