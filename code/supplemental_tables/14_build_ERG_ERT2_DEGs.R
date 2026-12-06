#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

input_dir <- "data/figure8/D2MR73_ERG_rescue"
source_dir <- "output/figure8/source_data"

dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

x <- fread(file.path(input_dir, "D2MR73-expression-matrix.tsv"))
meta <- fread(file.path(input_dir, "D2MR73_metadata.tsv"))

setorder(meta, sample_number)

stopifnot(
  nrow(meta) == 18L,
  length(unique(meta$condition)) == 6L,
  length(unique(meta$replicate)) == 3L
)

count_cols <- paste0(meta$sample_id, "_count")

stopifnot(all(count_cols %in% names(x)))

count_mat <- as.matrix(x[, ..count_cols])

rownames(count_mat) <- x$gene_id
colnames(count_mat) <- meta$sample_id
storage.mode(count_mat) <- "numeric"

rounding_qc <- data.table(
  sample_id = colnames(count_mat),
  original_sum = colSums(count_mat),
  rounded_sum = colSums(round(count_mat)),
  fractional_entries = colSums(
    abs(count_mat - round(count_mat)) > 1e-8
  )
)

rounding_qc[
  ,
  percent_difference :=
    100 * (rounded_sum - original_sum) / original_sum
]

fwrite(
  rounding_qc,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_rounding_QC.tsv"
  ),
  sep = "\t"
)

count_mat <- round(count_mat)
storage.mode(count_mat) <- "integer"

keep <- rowSums(count_mat >= 10) >= 2

count_mat <- count_mat[
  keep,
  ,
  drop = FALSE
]

meta[
  ,
  replicate := factor(replicate)
]

meta[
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
    )
  )
]

coldata <- data.frame(
  row.names = meta$sample_id,
  replicate = meta$replicate,
  condition = meta$condition
)

stopifnot(
  identical(
    colnames(count_mat),
    rownames(coldata)
  )
)

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = coldata,
  design = ~ replicate + condition
)

dds <- DESeq(dds, quiet = TRUE)

anno <- unique(
  x[
    ,
    .(
      gene_id,
      gene_name,
      gene_biotype
    )
  ]
)

format_result <- function(res, name) {

  z <- as.data.table(
    as.data.frame(res),
    keep.rownames = "gene_id"
  )

  z <- merge(
    z,
    anno,
    by = "gene_id",
    all.x = TRUE
  )

  z[
    ,
    contrast := name
  ]

  z[
    ,
    significant :=
      !is.na(padj) &
      padj < 0.05 &
      abs(log2FoldChange) > 1
  ]

  z[
    ,
    direction := fifelse(
      significant & log2FoldChange > 1,
      "Up",
      fifelse(
        significant & log2FoldChange < -1,
        "Down",
        "Not significant"
      )
    )
  ]

  z[, abs_lfc := abs(log2FoldChange)]

  setorder(
    z,
    padj,
    -abs_lfc,
    na.last = TRUE
  )

  z[, abs_lfc := NULL]

  setcolorder(
    z,
    c(
      "contrast",
      "gene_id",
      "gene_name",
      "gene_biotype",
      "baseMean",
      "log2FoldChange",
      "lfcSE",
      "stat",
      "pvalue",
      "padj",
      "significant",
      "direction"
    )
  )

  z
}

run_contrast <- function(numerator, denominator, name) {

  res <- results(
    dds,
    contrast = c(
      "condition",
      numerator,
      denominator
    ),
    alpha = 0.05
  )

  format_result(res, name)
}

results_list <- list(
  DOX_vs_control = run_contrast(
    "DOX",
    "control",
    "DOX_vs_control"
  ),

  OHT_low_vs_control = run_contrast(
    "OHT_low",
    "control",
    "OHT_low_vs_control"
  ),

  OHT_high_vs_control = run_contrast(
    "OHT_high",
    "control",
    "OHT_high_vs_control"
  ),

  DOX_OHT_low_vs_DOX = run_contrast(
    "DOX_OHT_low",
    "DOX",
    "DOX_OHT_low_vs_DOX"
  ),

  DOX_OHT_high_vs_DOX = run_contrast(
    "DOX_OHT_high",
    "DOX",
    "DOX_OHT_high_vs_DOX"
  ),

  DOX_OHT_high_vs_low = run_contrast(
    "DOX_OHT_high",
    "DOX_OHT_low",
    "DOX_OHT_high_vs_low"
  )
)

for (nm in names(results_list)) {

  fwrite(
    results_list[[nm]],
    file.path(
      source_dir,
      paste0(
        "Figure7_ERG_rescue_DESeq2_",
        nm,
        ".tsv.gz"
      )
    ),
    sep = "\t"
  )
}

all_results <- rbindlist(
  results_list,
  use.names = TRUE,
  fill = TRUE
)

stopifnot(
  nrow(all_results) == 92844L,
  uniqueN(all_results$contrast) == 6L,
  all_results[
    contrast == "DOX_OHT_low_vs_DOX" &
      direction == "Up",
    .N
  ] == 62L,
  all_results[
    contrast == "DOX_OHT_low_vs_DOX" &
      direction == "Down",
    .N
  ] == 35L,
  all_results[
    contrast == "DOX_OHT_high_vs_DOX" &
      direction == "Up",
    .N
  ] == 142L,
  all_results[
    contrast == "DOX_OHT_high_vs_DOX" &
      direction == "Down",
    .N
  ] == 100L
)

fwrite(
  all_results,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_DESeq2_all_contrasts.tsv.gz"
  ),
  sep = "\t"
)

dir.create(
  "output/supplemental_tables",
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  all_results,
  "output/supplemental_tables/Table_S14_ERG_ERT2_DEGs.tsv.gz",
  sep = "\t"
)

summary_dt <- rbindlist(
  lapply(
    results_list,
    function(z) {
      z[
        ,
        .(
          contrast = unique(contrast),
          genes_tested = .N,
          significant = sum(significant, na.rm = TRUE),
          up = sum(direction == "Up", na.rm = TRUE),
          down = sum(direction == "Down", na.rm = TRUE)
        )
      ]
    }
  )
)

fwrite(
  summary_dt,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_DESeq2_contrast_summary.tsv"
  ),
  sep = "\t"
)

genes_of_interest <- all_results[
  gene_name %in% c(
    "ERG",
    "IKZF1"
  )
]

fwrite(
  genes_of_interest,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_ERG_IKZF1_all_contrasts.tsv"
  ),
  sep = "\t"
)

norm <- counts(
  dds,
  normalized = TRUE
)

norm_dt <- as.data.table(
  norm,
  keep.rownames = "gene_id"
)

norm_dt <- merge(
  anno,
  norm_dt,
  by = "gene_id",
  all.y = TRUE
)

fwrite(
  norm_dt,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_DESeq2_normalized_counts.tsv.gz"
  ),
  sep = "\t"
)

cat("\n===== ERG RESCUE DIRECT CONTRASTS =====\n")
print(summary_dt)

cat("\n===== ERG / IKZF1 =====\n")
print(
  genes_of_interest[
    ,
    .(
      contrast,
      gene_name,
      log2FoldChange,
      pvalue,
      padj
    )
  ]
)

cat("\nGenes retained:", nrow(dds), "\n")
cat("Samples:", ncol(dds), "\n")
