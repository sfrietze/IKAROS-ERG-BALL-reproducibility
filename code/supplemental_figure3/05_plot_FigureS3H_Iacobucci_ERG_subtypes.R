#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

input_file <- "data/supplemental_figure3/iacobucci/Iacobucci_diagnosis_ERG_pseudobulk.tsv"
output_dir <- "output/supplemental_figure3"
source_dir <- file.path(output_dir, "source_data")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

df <- fread(input_file)

state_columns <- c(
  "DevState__HSC_MPP",
  "DevState__Myeloid_Prog",
  "DevState__Pre_pDC",
  "DevState__Early_Lymphoid",
  "DevState__Pro_B",
  "DevState__Pre_B"
)

required_columns <- c(
  "sample",
  "subtype",
  "ERG_CPM",
  "log2_ERG_CPM_plus_1",
  state_columns
)

missing_columns <- setdiff(required_columns, names(df))

if (length(missing_columns)) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}

if (nrow(df) != 84L) {
  stop("Expected 84 diagnosis samples; found ", nrow(df))
}

if (anyDuplicated(df$sample)) {
  stop("Duplicate sample names detected.")
}

state_matrix <- as.matrix(df[, ..state_columns])
state_matrix_z <- scale(state_matrix)

pca <- prcomp(
  state_matrix_z,
  center = FALSE,
  scale. = FALSE
)

df[, DevState_PC1 := pca$x[, "PC1"]]

subtype_summary <- df[
  ,
  .(
    n = .N,
    median_ERG_CPM = median(ERG_CPM),
    mean_ERG_CPM = mean(ERG_CPM),
    median_log2_ERG_CPM_plus_1 = median(log2_ERG_CPM_plus_1),
    mean_DevState_PC1 = mean(DevState_PC1)
  ),
  by = subtype
][order(mean_DevState_PC1)]

subtype_test <- kruskal.test(
  log2_ERG_CPM_plus_1 ~ subtype,
  data = df
)

test_table <- data.table(
  test = "Kruskal-Wallis",
  n = nrow(df),
  groups = uniqueN(df$subtype),
  statistic = unname(subtype_test$statistic),
  degrees_freedom = unname(subtype_test$parameter),
  p_value = subtype_test$p.value
)

df[, subtype_plot := factor(
  subtype,
  levels = subtype_summary$subtype
)]

fwrite(
  df[, .(
    sample,
    subtype,
    ERG_CPM,
    log2_ERG_CPM_plus_1
  )],
  file.path(
    source_dir,
    "FigureS3H_Iacobucci_ERG_subtypes_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  subtype_summary,
  file.path(
    source_dir,
    "FigureS3H_Iacobucci_ERG_subtypes_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  test_table,
  file.path(
    source_dir,
    "FigureS3H_Iacobucci_ERG_subtypes_statistics.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  df,
  aes(
    x = subtype_plot,
    y = log2_ERG_CPM_plus_1
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.65
  ) +
  geom_jitter(
    width = 0.14,
    height = 0,
    size = 1.8,
    alpha = 0.8
  ) +
  labs(
    x = NULL,
    y = expression(log[2](ERG~CPM + 1))
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(
    output_dir,
    "FigureS3H_Iacobucci_ERG_by_subtype.pdf"
  ),
  p,
  width = 9,
  height = 5.2
)

cat("Wrote Figure S3H Iacobucci ERG subtype analysis.\n")
print(test_table)
