#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

counts_file <- "data/rna/patient_cohort/EGA_counts.txt.gz"
metadata_file <- paste0(
  "data/rna/patient_cohort/",
  "KimBCRABLdata_IKZF1status_subtype.csv"
)

signature_file <- paste0(
  "output/figure8/final/source_data/",
  "Figure8G_79gene_IK1_ERG_threeway_heatmap.tsv"
)

gene_map_file <- paste0(
  "output/figure8/source_data/",
  "Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
)

figure_dir <- "output/figure8/final"
source_dir <- "output/figure8/final/source_data"

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  source_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

counts <- fread(
  counts_file,
  skip = 1,
  check.names = FALSE
)

metadata <- fread(
  metadata_file
)

sig <- fread(
  signature_file
)

gene_map <- fread(
  gene_map_file
)

sig <- sig[
  mechanistic_class ==
    "IK1 down / ERG loss down / ERG rescue up"
]

if (nrow(sig) != 23L) {
  stop(
    "Expected 23 genes in IK1-down / ERG-loss-down / ERG-rescue-up class; found ",
    nrow(sig)
  )
}

sig_genes <- unique(
  sig$gene_name
)

cat("\n===== EXPERIMENTAL SIGNATURE =====\n")
cat("Genes:", length(sig_genes), "\n")
print(
  sig[
    order(IK1_log2FC),
    .(
      gene_name,
      IK1_log2FC,
      ERG_log2FC,
      rescue_high_log2FC
    )
  ]
)

gene_map[
  ,
  gene_id := sub(
    "\\..*$",
    "",
    gene_id
  )
]

gene_map <- unique(
  gene_map[
    gene_name %chin% sig_genes,
    .(
      gene_name,
      gene_id
    )
  ]
)

ambiguous <- gene_map[
  ,
  .N,
  by = gene_name
][
  N > 1
]

if (nrow(ambiguous)) {
  cat("\nWARNING: multiple Ensembl IDs for:\n")
  print(ambiguous)
}

gene_map <- gene_map[
  !duplicated(gene_name)
]

missing_map <- setdiff(
  sig_genes,
  gene_map$gene_name
)

if (length(missing_map)) {
  stop(
    "Signature genes missing Ensembl mapping: ",
    paste(missing_map, collapse = ", ")
  )
}

required_count_columns <- c(
  "Geneid",
  "Chr",
  "Start",
  "End",
  "Strand",
  "Length"
)

required_metadata_columns <- c(
  "sample",
  "ikzf1 status",
  "subtype"
)

if (!all(required_count_columns %in% names(counts))) {
  stop(
    "The featureCounts annotation columns are incomplete."
  )
}

if (!all(required_metadata_columns %in% names(metadata))) {
  stop(
    "The sample metadata columns are incomplete."
  )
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
  stop(
    "Duplicate sample names produced from count headers."
  )
}

setnames(
  counts,
  sample_columns,
  sample_names
)

counts[
  ,
  Geneid_clean := sub(
    "\\..*$",
    "",
    Geneid
  )
]

missing_samples <- setdiff(
  metadata$sample,
  sample_names
)

unannotated_samples <- setdiff(
  sample_names,
  metadata$sample
)

if (length(missing_samples)) {
  stop(
    "Metadata samples missing from count matrix: ",
    paste(missing_samples, collapse = ", ")
  )
}

if (length(unannotated_samples)) {
  stop(
    "Count samples missing from metadata: ",
    paste(unannotated_samples, collapse = ", ")
  )
}

count_matrix <- as.matrix(
  counts[
    ,
    ..sample_names
  ]
)

storage.mode(
  count_matrix
) <- "numeric"

rownames(
  count_matrix
) <- counts$Geneid_clean

library_sizes <- colSums(
  count_matrix,
  na.rm = TRUE
)

if (any(library_sizes <= 0)) {
  stop(
    "One or more samples have non-positive library sizes."
  )
}

cpm_matrix <- sweep(
  count_matrix,
  2,
  library_sizes,
  "/"
) * 1e6

cohort <- metadata[
  `ikzf1 status` %chin% c(
    "1 copy loss",
    "WT"
  )
]

cohort[
  ,
  group := factor(
    fifelse(
      `ikzf1 status` == "1 copy loss",
      "IKZF1-del",
      "WT"
    ),
    levels = c(
      "IKZF1-del",
      "WT"
    )
  )
]

if (
  nrow(cohort) != 44L ||
  cohort[group == "IKZF1-del", .N] != 33L ||
  cohort[group == "WT", .N] != 11L
) {
  stop(
    "Unexpected cohort. Expected 33 IKZF1-del and 11 WT samples."
  )
}

cohort_samples <- cohort$sample

gene_map[
  ,
  present := gene_id %chin% rownames(cpm_matrix)
]

if (any(!gene_map$present)) {
  cat("\nSignature genes absent from count matrix:\n")
  print(
    gene_map[
      present == FALSE
    ]
  )
}

gene_map <- gene_map[
  present == TRUE
]

if (nrow(gene_map) < 20L) {
  stop(
    "Too few signature genes available in patient count matrix: ",
    nrow(gene_map)
  )
}

expr <- cpm_matrix[
  gene_map$gene_id,
  cohort_samples,
  drop = FALSE
]

rownames(expr) <- gene_map$gene_name

log_expr <- log2(
  expr + 1
)

z_expr <- t(
  scale(
    t(log_expr)
  )
)

z_expr[
  !is.finite(z_expr)
] <- 0

signature_score <- colMeans(
  z_expr,
  na.rm = TRUE
)

score_dt <- data.table(
  sample = names(signature_score),
  signature_score = as.numeric(signature_score)
)

score_dt <- merge(
  cohort,
  score_dt,
  by = "sample"
)

score_test_two <- wilcox.test(
  signature_score ~ group,
  data = score_dt,
  alternative = "two.sided",
  exact = FALSE
)

score_test_one <- wilcox.test(
  signature_score ~ group,
  data = score_dt,
  alternative = "greater",
  exact = FALSE
)

score_summary <- score_dt[
  ,
  .(
    n = .N,
    median = median(signature_score),
    mean = mean(signature_score),
    Q1 = quantile(signature_score, 0.25),
    Q3 = quantile(signature_score, 0.75)
  ),
  by = group
]

score_test_dt <- data.table(
  signature = "23-gene IK1-down / ERG-loss-down / ERG-rescue-up",
  n_genes_total = length(sig_genes),
  n_genes_scored = nrow(gene_map),
  n_IKZF1_del = score_dt[
    group == "IKZF1-del",
    .N
  ],
  n_WT = score_dt[
    group == "WT",
    .N
  ],
  two_sided_wilcox_p = score_test_two$p.value,
  one_sided_wilcox_p = score_test_one$p.value
)

sample_order <- score_dt[
  order(
    group,
    -signature_score,
    sample
  ),
  sample
]

score_dt[
  ,
  sample := factor(
    sample,
    levels = sample_order
  )
]

sig_order <- sig[
  gene_name %chin% rownames(z_expr)
][
  order(IK1_log2FC),
  gene_name
]

heat_dt <- as.data.table(
  as.table(
    z_expr[
      sig_order,
      sample_order,
      drop = FALSE
    ]
  )
)

setnames(
  heat_dt,
  c(
    "gene",
    "sample",
    "z"
  )
)

heat_dt[
  ,
  gene := factor(
    gene,
    levels = rev(sig_order)
  )
]

heat_dt[
  ,
  sample := factor(
    sample,
    levels = sample_order
  )
]

ann_dt <- score_dt[
  ,
  .(
    sample,
    group
  )
]

group_colors <- c(
  "IKZF1-del" = "#61C3C7",
  "WT" = "#294394"
)

p_ann <- ggplot(
  ann_dt,
  aes(
    x = sample,
    y = 1,
    fill = group
  )
) +
  geom_tile() +
  scale_fill_manual(
    values = group_colors,
    name = expression(
      italic(IKZF1)
    )
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_void(
    base_size = 9
  ) +
  theme(
    legend.position = "right",
    plot.margin = margin(
      0, 5, 0, 5
    )
  )

p_heat <- ggplot(
  heat_dt,
  aes(
    x = sample,
    y = gene,
    fill = z
  )
) +
  geom_tile() +
  scale_fill_gradient2(
    low = "#3B4CC0",
    mid = "white",
    high = "#B40426",
    midpoint = 0,
    limits = c(-2.5, 2.5),
    oob = scales::squish,
    name = "Expression\nz-score"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(
    base_size = 8.5
  ) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.text.y = element_text(
      face = "italic",
      colour = "black",
      size = 7
    ),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.5
    ),
    legend.position = "right"
  )

pA <- p_ann / p_heat +
  plot_layout(
    heights = c(
      0.35,
      5
    ),
    guides = "collect"
  )

p_score_label <- paste0(
  "P = ",
  formatC(
    score_test_two$p.value,
    format = "g",
    digits = 2
  )
)

pB <- ggplot(
  score_dt,
  aes(
    x = group,
    y = signature_score,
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
      width = 0.04,
      seed = 2
    ),
    size = 2.0,
    alpha = 0.9
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(score_dt$signature_score) +
      0.12 *
      diff(range(score_dt$signature_score)),
    label = p_score_label,
    size = 3.4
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
  labs(
    x = NULL,
    y = "23-gene signature score"
  ) +
  guides(
    colour = "none"
  ) +
  theme_classic(
    base_size = 10
  ) +
  theme(
    axis.text.x = element_text(
      size = 10,
      colour = "black"
    ),
    axis.text.y = element_text(
      size = 9,
      colour = "black"
    )
  )

representative_genes <- c(
  "ADGRF1",
  "ITGA6"
)

representative_genes <- representative_genes[
  representative_genes %chin% rownames(log_expr)
]

individual_test_file <- paste0(
  "output/figure8/final/source_data/",
  "Figure8I_patient_23gene_individual_gene_tests.tsv"
)

if (!file.exists(individual_test_file)) {
  stop(
    "Run 04z_test_Figure8I_patient_23gene_individual_genes.R first."
  )
}

individual_tests <- fread(individual_test_file)

individual_tests <- individual_tests[
  gene_name %chin% representative_genes
]

if (nrow(individual_tests) != length(representative_genes)) {
  stop("Could not recover FDR results for all representative genes.")
}

cat(
  "\n===== REPRESENTATIVE GENES =====\n"
)

cat(
  paste(
    representative_genes,
    collapse = ", "
  ),
  "\n"
)

gene_plot_dt <- rbindlist(
  lapply(
    representative_genes,
    function(g) {
      z <- data.table(
        sample = cohort_samples,
        CPM = as.numeric(
          expr[g, cohort_samples]
        ),
        gene = g
      )

      merge(
        cohort,
        z,
        by = "sample"
      )
    }
  )
)

gene_stats <- gene_plot_dt[
  ,
  {
    wt <- wilcox.test(
      CPM ~ group,
      data = .SD,
      alternative = "two.sided",
      exact = FALSE
    )

    .(
      n_IKZF1_del = sum(
        group == "IKZF1-del"
      ),
      n_WT = sum(
        group == "WT"
      ),
      median_IKZF1_del = median(
        CPM[group == "IKZF1-del"]
      ),
      median_WT = median(
        CPM[group == "WT"]
      ),
      pvalue = wt$p.value
    )
  },
  by = gene
]

gene_plot_dt <- merge(
  gene_plot_dt,
  gene_stats[
    ,
    .(
      gene,
      pvalue
    )
  ],
  by = "gene"
)

gene_plot_dt <- merge(
  gene_plot_dt,
  individual_tests[
    ,
    .(
      gene = gene_name,
      padj_BH
    )
  ],
  by = "gene",
  all.x = TRUE
)

gene_plot_dt[
  ,
  p_label := paste0(
    "FDR = ",
    formatC(
      padj_BH,
      format = "f",
      digits = 3
    )
  )
]

pC <- ggplot(
  gene_plot_dt,
  aes(
    x = group,
    y = CPM,
    colour = group
  )
) +
  geom_boxplot(
    width = 0.60,
    fill = NA,
    outlier.shape = NA,
    linewidth = 0.7
  ) +
  geom_point(
    position = position_jitter(
      width = 0.035,
      seed = 2
    ),
    size = 1.5,
    alpha = 0.85
  ) +
  facet_wrap(
    ~ gene,
    scales = "free_y",
    nrow = 1,
    labeller = labeller(
      gene = function(x) {
        x
      }
    )
  ) +
  geom_text(
    data = gene_plot_dt[
      ,
      .(
        y = max(CPM) * 1.08,
        p_label = first(p_label)
      ),
      by = gene
    ],
    aes(
      x = 1.5,
      y = y,
      label = p_label
    ),
    inherit.aes = FALSE,
    size = 2.8
  ) +
  scale_colour_manual(
    values = group_colors
  ) +
  scale_x_discrete(
    labels = c(
      "IKZF1-del" = "del",
      "WT" = "WT"
    )
  ) +
  labs(
    x = NULL,
    y = "CPM"
  ) +
  guides(
    colour = "none"
  ) +
  theme_classic(
    base_size = 8.5
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "italic",
      size = 10
    ),
    axis.text.x = element_text(
      colour = "black"
    ),
    axis.text.y = element_text(
      colour = "black"
    )
  )

p_final <- wrap_plots(
  list(
    wrap_plots(pA),
    pB,
    pC
  ),
  ncol = 3,
  widths = c(
    1.8,
    0.8,
    2.0
  )
) +
  plot_annotation(
    tag_levels = "A"
  )

ggsave(
  file.path(
    figure_dir,
    "Figure8I_patient_IK1_ERG_signature.pdf"
  ),
  p_final,
  width = 10.5,
  height = 5.3,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure8I_patient_IK1_ERG_signature.png"
  ),
  p_final,
  width = 10.5,
  height = 5.3,
  dpi = 400,
  bg = "white"
)

fwrite(
  sig[
    gene_name %chin% gene_map$gene_name,
    .(
      gene_name,
      IK1_log2FC,
      IK1_padj,
      ERG_log2FC,
      ERG_padj,
      rescue_high_log2FC,
      rescue_high_padj,
      mechanistic_class
    )
  ],
  file.path(
    source_dir,
    "Figure8I_patient_23gene_signature_definition.tsv"
  ),
  sep = "\t"
)

fwrite(
  score_dt,
  file.path(
    source_dir,
    "Figure8I_patient_23gene_signature_scores.tsv"
  ),
  sep = "\t"
)

fwrite(
  score_summary,
  file.path(
    source_dir,
    "Figure8I_patient_23gene_signature_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  score_test_dt,
  file.path(
    source_dir,
    "Figure8I_patient_23gene_signature_test.tsv"
  ),
  sep = "\t"
)

fwrite(
  heat_dt,
  file.path(
    source_dir,
    "Figure8I_patient_23gene_signature_heatmap.tsv"
  ),
  sep = "\t"
)

fwrite(
  gene_plot_dt,
  file.path(
    source_dir,
    "Figure8I_patient_representative_gene_CPM.tsv"
  ),
  sep = "\t"
)

fwrite(
  gene_stats,
  file.path(
    source_dir,
    "Figure8I_patient_representative_gene_statistics.tsv"
  ),
  sep = "\t"
)

cat(
  "\n===== SIGNATURE SCORE =====\n"
)

print(
  score_summary
)

cat(
  "\nTwo-sided Wilcoxon P = ",
  format(
    score_test_two$p.value,
    digits = 8
  ),
  "\n",
  sep = ""
)

cat(
  "One-sided Wilcoxon P (IKZF1-del > WT) = ",
  format(
    score_test_one$p.value,
    digits = 8
  ),
  "\n",
  sep = ""
)

cat(
  "\n===== REPRESENTATIVE GENES =====\n"
)

print(
  gene_stats
)

cat(
  "\nWrote Figure8I patient signature analysis.\n"
)
