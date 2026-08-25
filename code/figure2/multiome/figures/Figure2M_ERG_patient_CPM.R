suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

counts_file <- "data/rna/patient_cohort/EGA_counts.txt.gz"
metadata_file <- paste0(
  "data/rna/patient_cohort/",
  "KimBCRABLdata_IKZF1status_subtype.csv"
)

figure_dir <- "output/figure2/figures"
source_dir <- "output/figure2/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

counts <- fread(
  counts_file,
  skip = 1,
  check.names = FALSE
)

metadata <- fread(metadata_file)

required_count_columns <- c(
  "Geneid", "Chr", "Start", "End", "Strand", "Length"
)

required_metadata_columns <- c(
  "sample", "ikzf1 status", "subtype"
)

if (!all(required_count_columns %in% names(counts))) {
  stop("The featureCounts annotation columns are incomplete.")
}

if (!all(required_metadata_columns %in% names(metadata))) {
  stop("The sample metadata columns are incomplete.")
}

sample_columns <- setdiff(
  names(counts),
  required_count_columns
)

sample_names <- sub(
  "_RNAseq\\.bam$",
  "",
  basename(sample_columns)
)

if (anyDuplicated(sample_names)) {
  stop("Duplicate sample names were produced from the count headers.")
}

setnames(
  counts,
  sample_columns,
  sample_names
)

missing_samples <- setdiff(
  metadata$sample,
  sample_names
)

unannotated_samples <- setdiff(
  sample_names,
  metadata$sample
)

if (length(missing_samples) > 0) {
  stop(
    "Metadata samples missing from count matrix: ",
    paste(missing_samples, collapse = ", ")
  )
}

if (length(unannotated_samples) > 0) {
  stop(
    "Count samples missing from metadata: ",
    paste(unannotated_samples, collapse = ", ")
  )
}

count_matrix <- as.matrix(
  counts[, ..sample_names]
)

storage.mode(count_matrix) <- "numeric"
rownames(count_matrix) <- counts$Geneid

library_sizes <- colSums(
  count_matrix,
  na.rm = TRUE
)

if (any(library_sizes <= 0)) {
  stop("One or more samples have non-positive library sizes.")
}

cpm_matrix <- sweep(
  count_matrix,
  2,
  library_sizes,
  "/"
) * 1e6

erg_id <- "ENSG00000157554"

if (sum(rownames(cpm_matrix) == erg_id) != 1) {
  stop("Expected exactly one ERG row: ", erg_id)
}

erg_data <- data.table(
  sample = sample_names,
  raw_count = as.numeric(count_matrix[erg_id, ]),
  library_size = as.numeric(library_sizes),
  CPM = as.numeric(cpm_matrix[erg_id, ])
)

plot_data <- merge(
  metadata,
  erg_data,
  by = "sample"
)

plot_data <- plot_data[
  `ikzf1 status` %chin% c(
    "1 copy loss",
    "WT"
  )
]

plot_data[
  ,
  group := factor(
    fifelse(
      `ikzf1 status` == "1 copy loss",
      "IKZF1-del",
      "WT"
    ),
    levels = c("IKZF1-del", "WT")
  )
]

plot_data[
  ,
  sample_type := fifelse(
    grepl("-D$", sample),
    "Diagnosis",
    fifelse(
      grepl("-R$", sample),
      "Relapse",
      "Unknown"
    )
  )
]

group_sizes <- plot_data[, .N, by = group]

if (
  nrow(plot_data) != 44L ||
  group_sizes[group == "IKZF1-del", N] != 33L ||
  group_sizes[group == "WT", N] != 11L
) {
  stop(
    "Unexpected cohort. Expected 33 one-copy-loss and 11 WT samples."
  )
}

wilcox_one_sided <- wilcox.test(
  CPM ~ group,
  data = plot_data,
  alternative = "greater",
  exact = FALSE
)

wilcox_two_sided <- wilcox.test(
  CPM ~ group,
  data = plot_data,
  alternative = "two.sided",
  exact = FALSE
)

summary_data <- plot_data[
  ,
  .(
    n = .N,
    minimum_CPM = min(CPM),
    Q1_CPM = quantile(CPM, 0.25),
    median_CPM = median(CPM),
    mean_CPM = mean(CPM),
    Q3_CPM = quantile(CPM, 0.75),
    maximum_CPM = max(CPM)
  ),
  by = group
]

test_data <- data.table(
  gene_id = erg_id,
  gene_symbol = "ERG",
  comparison = "IKZF1 one-copy loss greater than WT",
  expression_unit = "CPM",
  test = "One-sided Wilcoxon rank-sum test",
  alternative = "IKZF1-del > WT",
  exact = FALSE,
  n_IKZF1_del = sum(plot_data$group == "IKZF1-del"),
  n_WT = sum(plot_data$group == "WT"),
  one_sided_p = wilcox_one_sided$p.value,
  two_sided_p = wilcox_two_sided$p.value
)

setorder(
  plot_data,
  group,
  CPM,
  sample
)

fwrite(
  plot_data[
    ,
    .(
      sample,
      sample_type,
      ikzf1_status = `ikzf1 status`,
      subtype,
      group,
      raw_count,
      library_size,
      CPM
    )
  ],
  file.path(
    source_dir,
    "Figure2M_ERG_patient_CPM_sample_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_data,
  file.path(
    source_dir,
    "Figure2M_ERG_patient_CPM_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  test_data,
  file.path(
    source_dir,
    "Figure2M_ERG_patient_CPM_test.tsv"
  ),
  sep = "\t"
)

p_label <- paste0(
  "P = ",
  formatC(
    wilcox_one_sided$p.value,
    format = "f",
    digits = 3
  )
)

group_colors <- c(
  "IKZF1-del" = "#61C3C7",
  "WT" = "#294394"
)

p <- ggplot(
  plot_data,
  aes(
    x = group,
    y = CPM,
    colour = group
  )
) +
  geom_boxplot(
    width = 0.62,
    fill = NA,
    outlier.shape = NA,
    linewidth = 0.8
  ) +
  geom_point(
    position = position_jitter(
      width = 0.035,
      height = 0,
      seed = 2
    ),
    size = 2.2,
    alpha = 0.95
  ) +
  annotate(
    "text",
    x = 1.5,
    y = 665,
    label = p_label,
    size = 3.7
  ) +
  scale_colour_manual(
    values = group_colors
  ) +
  scale_x_discrete(
    labels = c(
      "IKZF1-del" = expression(
        italic(IKZF1)*"-del"
      ),
      "WT" = "WT"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 700),
    breaks = c(0, 200, 400, 600),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = expression(italic(ERG)),
    x = NULL,
    y = "CPM"
  ) +
  guides(colour = "none") +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 15,
      margin = margin(b = 3)
    ),
    axis.title.y = element_text(
      size = 11,
      margin = margin(r = 6)
    ),
    axis.text.x = element_text(
      size = 11,
      colour = "black"
    ),
    axis.text.y = element_text(
      size = 10,
      colour = "black"
    ),
    axis.line = element_line(
      linewidth = 0.75,
      colour = "grey20"
    ),
    axis.ticks = element_line(
      linewidth = 0.75,
      colour = "grey20"
    ),
    plot.margin = margin(6, 7, 5, 6)
  )

ggsave(
  file.path(
    figure_dir,
    "Figure2M_ERG_patient_CPM.pdf"
  ),
  p,
  width = 2.45,
  height = 3.15,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure2M_ERG_patient_CPM.png"
  ),
  p,
  width = 2.45,
  height = 3.15,
  dpi = 400,
  bg = "white"
)

cat("\nCohort composition:\n")
print(
  plot_data[
    ,
    .N,
    by = .(
      group,
      sample_type
    )
  ]
)

cat("\nERG CPM summary:\n")
print(summary_data)

cat(
  "\nOne-sided Wilcoxon P = ",
  format(wilcox_one_sided$p.value, digits = 10),
  "\nTwo-sided Wilcoxon P = ",
  format(wilcox_two_sided$p.value, digits = 10),
  "\n",
  sep = ""
)
