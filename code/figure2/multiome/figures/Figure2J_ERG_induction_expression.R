suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

input_file <- "data/rna/induction_TPM.tsv.gz"
metadata_file <- "data/rna/sample_metadata.tsv"
figure_dir <- "output/figure2/figures"
source_dir <- "output/figure2/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

tpm <- fread(input_file)
metadata <- fread(metadata_file)

required_metadata <- c(
  "sample",
  "cell_line",
  "condition",
  "replicate"
)

if (!all(required_metadata %in% names(metadata))) {
  stop("sample_metadata.tsv is missing required columns.")
}

missing_samples <- setdiff(metadata$sample, names(tpm))

if (length(missing_samples) > 0) {
  stop(
    "Samples absent from TPM matrix: ",
    paste(missing_samples, collapse = ", ")
  )
}

erg <- tpm[Gene == "ERG"]

if (nrow(erg) != 1) {
  stop("Expected exactly one ERG row.")
}

plot_data <- melt(
  erg,
  id.vars = c(
    "GeneID",
    "Gene",
    "gene_length_bp"
  ),
  measure.vars = metadata$sample,
  variable.name = "sample",
  value.name = "TPM"
)

plot_data <- merge(
  plot_data,
  metadata,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

plot_data[
  ,
  condition := factor(
    condition,
    levels = c("CON", "IK1")
  )
]

plot_data[
  ,
  cell_line := factor(
    cell_line,
    levels = c("MXP5", "PDX2")
  )
]

summary_data <- plot_data[
  ,
  .(
    mean_TPM = mean(TPM),
    SEM = sd(TPM) / sqrt(.N),
    n = .N
  ),
  by = condition
]

fwrite(
  plot_data,
  file.path(
    source_dir,
    "Figure2J_ERG_induction_expression_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_data,
  file.path(
    source_dir,
    "Figure2J_ERG_induction_expression_summary.tsv"
  ),
  sep = "\t"
)

p <- ggplot() +
  geom_col(
    data = summary_data,
    aes(
      x = condition,
      y = mean_TPM,
      fill = condition
    ),
    width = 0.58
  ) +
  geom_errorbar(
    data = summary_data,
    aes(
      x = condition,
      ymin = mean_TPM - SEM,
      ymax = mean_TPM + SEM
    ),
    width = 0.16,
    linewidth = 0.8
  ) +
  geom_point(
    data = plot_data,
    aes(
      x = condition,
      y = TPM,
      colour = cell_line
    ),
    position = position_jitter(
      width = 0.07,
      height = 0,
      seed = 1
    ),
    size = 2.5
  ) +
  scale_fill_manual(
    values = c(
      CON = "#9ED5E5",
      IK1 = "#34349B"
    )
  ) +
  scale_colour_manual(
    values = c(
      MXP5 = "black",
      PDX2 = "grey65"
    ),
    name = "cell line"
  ) +
  labs(
    title = expression(italic(ERG)),
    x = NULL,
    y = "TPM"
  ) +
  guides(fill = "none") +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 15
    ),
    legend.position = "right"
  )

ggsave(
  file.path(
    figure_dir,
    "Figure2J_ERG_induction_expression.pdf"
  ),
  p,
  width = 3.2,
  height = 3.4,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure2J_ERG_induction_expression.png"
  ),
  p,
  width = 3.2,
  height = 3.4,
  dpi = 400,
  bg = "white"
)

print(plot_data)
print(summary_data)
