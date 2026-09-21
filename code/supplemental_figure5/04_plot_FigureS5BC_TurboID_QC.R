#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DEP)
  library(SummarizedExperiment)
})

input_file <- "data/figure5/df_wide.rds"
out_dir <- "output/supplemental_figure5"
source_dir <- file.path(out_dir, "source_data")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

df <- readRDS(input_file)

samples <- c(
  "EV_R1", "EV_R2",
  "IK1_R1", "IK1_R2",
  "IK6_R1", "IK6_R2"
)

stopifnot(all(samples %in% colnames(df)))

mat <- as.matrix(df[, samples])
storage.mode(mat) <- "numeric"

if (any(!is.finite(mat))) {
  stop("Non-finite values present in TurboID abundance matrix.")
}

rownames(mat) <- make.unique(as.character(df$name))
colnames(mat) <- samples

condition <- c("EV", "EV", "IK1", "IK1", "IK6", "IK6")
replicate <- c("R1", "R2", "R1", "R2", "R1", "R2")

sample_info <- DataFrame(
  ID = samples,
  condition = condition,
  replicate = replicate,
  row.names = samples
)

dep <- SummarizedExperiment(
  assays = list(abundance = mat),
  colData = sample_info
)

## S5B: Pearson correlation across quantified proteins
cor_df <- DEP::plot_cor(
  dep,
  significant = FALSE,
  lower = 0,
  upper = 1,
  pal = "Reds",
  plot = FALSE
)

write.table(
  cbind(sample = rownames(cor_df), cor_df),
  file.path(source_dir, "FigureS5B_TurboID_Pearson_correlation.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

pdf(
  file.path(out_dir, "FigureS5B_TurboID_Pearson_correlation.pdf"),
  width = 5.5,
  height = 5.5
)

DEP::plot_cor(
  dep,
  significant = FALSE,
  lower = 0,
  upper = 1,
  pal = "Reds",
  indicate = NULL,
  font_size = 9
)

dev.off()

## S5C: PCA using top 200 proteins ranked by SD
pca_df <- DEP::plot_pca(
  dep,
  n = 200,
  indicate = c("condition", "replicate"),
  plot = FALSE
)

write.table(
  pca_df,
  file.path(source_dir, "FigureS5C_TurboID_PCA_coordinates.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

p <- DEP::plot_pca(
  dep,
  n = 200,
  indicate = c("condition", "replicate"),
  label = FALSE
)

ggplot2::ggsave(
  file.path(out_dir, "FigureS5C_TurboID_PCA.pdf"),
  p,
  width = 5,
  height = 4.5
)

cat("Proteins:", nrow(dep), "\n")
cat("Samples:", ncol(dep), "\n")
cat("S5B Pearson correlation written.\n")
cat("S5C DEP PCA: top 200 variable proteins written.\n")
