#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

## ------------------------------------------------------------
## Input / output
## ------------------------------------------------------------

counts_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_normalized_counts.tsv.gz"
)

qc_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_sample_QC.tsv"
)

outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

## Selected genes
genes <- c(
  "ITGA6",
  "IL6R",
  "CD34",
  "NRP1",
  "EMP1",
  "ECM1"
)

## ------------------------------------------------------------
## Read normalized counts
## ------------------------------------------------------------

counts <- fread(counts_file)
qc <- fread(qc_file)

## Keep only selected genes
x <- counts[gene_name %in% genes]

missing_genes <- setdiff(genes, x$gene_name)

if (length(missing_genes) > 0) {
  stop(
    "Missing genes: ",
    paste(missing_genes, collapse = ", ")
  )
}

## Identify sample columns
sample_cols <- intersect(
  names(counts),
  qc$sample_id
)

if (length(sample_cols) != 18) {
  stop(
    "Expected 18 sample columns but found ",
    length(sample_cols)
  )
}

## ------------------------------------------------------------
## Long format
## ------------------------------------------------------------

long <- melt(
  x,
  id.vars = c(
    "gene_id",
    "gene_name",
    "gene_biotype"
  ),
  measure.vars = sample_cols,
  variable.name = "sample_id",
  value.name = "normalized_count"
)

long <- merge(
  long,
  qc[
    ,
    .(
      sample_id,
      replicate,
      condition
    )
  ],
  by = "sample_id",
  all.x = TRUE
)

if (anyNA(long$condition)) {
  stop("Some samples could not be matched to QC metadata.")
}

## ------------------------------------------------------------
## Pretty condition names / ordering
## ------------------------------------------------------------

long[
  ,
  condition := factor(
    condition,
    levels = c(
      "control",
      "OHT_low",
      "OHT_high",
      "DOX",
      "DOX_OHT_low",
      "DOX_OHT_high"
    ),
    labels = c(
      "Control",
      "OHT low",
      "OHT high",
      "DOX",
      "DOX + OHT low",
      "DOX + OHT high"
    )
  )
]

long[
  ,
  gene_name := factor(
    gene_name,
    levels = genes
  )
]

## ------------------------------------------------------------
## Mean + SEM
## ------------------------------------------------------------

summary_dt <- long[
  ,
  .(
    mean = mean(normalized_count, na.rm = TRUE),
    sd = sd(normalized_count, na.rm = TRUE),
    n = sum(is.finite(normalized_count))
  ),
  by = .(
    gene_name,
    condition
  )
]

summary_dt[
  ,
  sem := sd / sqrt(n)
]

## ------------------------------------------------------------
## Export source data
## ------------------------------------------------------------

fwrite(
  long,
  file.path(
    srcdir,
    "Figure7_selected_rescue_genes_normalized_counts_samples.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    srcdir,
    "Figure7_selected_rescue_genes_normalized_counts_summary.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Plot
## ------------------------------------------------------------

p <- ggplot(
  summary_dt,
  aes(
    x = condition,
    y = mean
  )
) +

  geom_col(
    width = 0.72,
    fill = "grey78",
    color = "black",
    linewidth = 0.6
  ) +

  geom_errorbar(
    aes(
      ymin = pmax(0, mean - sem),
      ymax = mean + sem
    ),
    width = 0.18,
    linewidth = 0.65
  ) +

  geom_point(
    data = long,
    aes(
      x = condition,
      y = normalized_count
    ),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0.09,
      height = 0
    ),
    size = 1.8,
    color = "black"
  ) +

  facet_wrap(
    ~ gene_name,
    scales = "free_y",
    ncol = 3
  ) +

  labs(
    x = NULL,
    y = "DESeq2 normalized counts"
  ) +

  theme_classic(
    base_size = 11
  ) +

  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold",
      size = 11
    ),

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      color = "black",
      size = 8
    ),

    axis.text.y = element_text(
      color = "black"
    ),

    axis.title.y = element_text(
      size = 11
    ),

    panel.spacing = unit(
      0.8,
      "lines"
    )
  )

## ------------------------------------------------------------
## Save
## ------------------------------------------------------------

ggsave(
  file.path(
    outdir,
    "Figure7_selected_rescue_genes_normalized_counts.pdf"
  ),
  p,
  width = 8.2,
  height = 6.0,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_selected_rescue_genes_normalized_counts.png"
  ),
  p,
  width = 8.2,
  height = 6.0,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat("\n===== SELECTED GENES =====\n")
print(genes)

cat("\n===== SUMMARY =====\n")
print(summary_dt)

cat("\nDone.\n")
