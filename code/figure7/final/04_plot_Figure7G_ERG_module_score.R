#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

counts_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_normalized_counts.tsv.gz"
)

qc_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_sample_QC.tsv"
)

integration_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_IK1_ERG_CRISPRi_ERG_rescue_integration.tsv.gz"
)

outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

counts <- fread(counts_file, check.names = FALSE)
qc <- fread(qc_file)
integ <- fread(integration_file)

genes <- integ[
  module == "ERG-dependent IK1-down",
  gene_name
]

stopifnot(length(genes) == 85)

sample_cols <- setdiff(
  names(counts),
  c("gene_id", "gene_name", "gene_biotype")
)

setorder(qc, sample_number)

stopifnot(length(sample_cols) == nrow(qc))

sample_map <- data.table(
  count_column = sample_cols,
  sample_id = qc$sample_id,
  replicate = qc$replicate,
  condition = qc$condition
)

d <- counts[gene_name %in% genes]

stopifnot(uniqueN(d$gene_name) == 85)

mat <- as.matrix(d[, ..sample_cols])
storage.mode(mat) <- "numeric"

mat <- log2(mat + 1)

z <- t(scale(t(mat)))
z[!is.finite(z)] <- 0

scores <- data.table(
  count_column = sample_cols,
  module_score = colMeans(z)
)

scores <- merge(
  scores,
  sample_map,
  by = "count_column",
  all.x = TRUE
)

condition_levels <- c(
  "control",
  "OHT_low",
  "OHT_high",
  "DOX",
  "DOX_OHT_low",
  "DOX_OHT_high"
)

condition_labels <- c(
  "Control",
  "OHT low",
  "OHT high",
  "DOX",
  "DOX + OHT low",
  "DOX + OHT high"
)

scores[
  ,
  condition := factor(
    condition,
    levels = condition_levels,
    labels = condition_labels
  )
]

summary_dt <- scores[
  ,
  .(
    mean = mean(module_score),
    sem = sd(module_score) / sqrt(.N),
    n = .N
  ),
  by = condition
]

fwrite(
  scores,
  file.path(
    srcdir,
    "Figure7G_ERG_module_score_samples.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    srcdir,
    "Figure7G_ERG_module_score_summary.tsv"
  ),
  sep = "\t"
)

summary_dt[
  ,
  condition := factor(
    condition,
    levels = c(
      "Control",
      "OHT low",
      "OHT high",
      "DOX",
      "DOX + OHT low",
      "DOX + OHT high"
    )
  )
]

scores[
  ,
  condition := factor(
    condition,
    levels = c(
      "Control",
      "OHT low",
      "OHT high",
      "DOX",
      "DOX + OHT low",
      "DOX + OHT high"
    )
  )
]

p <- ggplot() +
  geom_hline(
    yintercept = 0,
    linewidth = 0.45,
    color = "grey65"
  ) +
  geom_col(
    data = summary_dt,
    mapping = aes(
      x = condition,
      y = mean
    ),
    width = 0.68,
    fill = "grey80",
    color = "black",
    linewidth = 0.6
  ) +
  geom_errorbar(
    data = summary_dt,
    mapping = aes(
      x = condition,
      ymin = mean - sem,
      ymax = mean + sem
    ),
    width = 0.16,
    linewidth = 0.6
  ) +
  geom_point(
    data = scores,
    mapping = aes(
      x = condition,
      y = module_score
    ),
    size = 2.8,
    position = position_jitter(
      width = 0.06,
      height = 0
    )
  ) +
  labs(
    x = NULL,
    y = "ERG-dependent IK1-down module score"
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    ),
    axis.line = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      color = "black"
    ),
    axis.text.y = element_text(
      color = "black"
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7G_ERG_module_score.pdf"
  ),
  p,
  width = 5.4,
  height = 4.7,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7G_ERG_module_score.png"
  ),
  p,
  width = 5.4,
  height = 4.7,
  units = "in",
  dpi = 300,
  bg = "white"
)

print(summary_dt)
