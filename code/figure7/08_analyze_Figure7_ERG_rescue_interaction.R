#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

input_dir <- "data/figure7/D2MR73_ERG_rescue"
source_dir <- "output/figure7/source_data"

dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

x <- fread(file.path(input_dir, "D2MR73-expression-matrix.tsv"))
meta <- fread(file.path(input_dir, "D2MR73_metadata.tsv"))

setorder(meta, sample_number)

count_cols <- paste0(meta$sample_id, "_count")

stopifnot(all(count_cols %in% names(x)))

count_mat <- as.matrix(x[, ..count_cols])
rownames(count_mat) <- x$gene_id
colnames(count_mat) <- meta$sample_id
storage.mode(count_mat) <- "numeric"

count_mat <- round(count_mat)
storage.mode(count_mat) <- "integer"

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

format_result <- function(res, contrast_name) {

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

  z[, contrast := contrast_name]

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

run_factorial <- function(dose) {

  if (dose == "low") {
    keep_conditions <- c(
      "control",
      "OHT_low",
      "DOX",
      "DOX_OHT_low"
    )
  } else {
    keep_conditions <- c(
      "control",
      "OHT_high",
      "DOX",
      "DOX_OHT_high"
    )
  }

  m <- copy(meta[condition %chin% keep_conditions])

  m[
    ,
    DOX_factor := factor(
      fifelse(
        condition %chin% c(
          "DOX",
          paste0("DOX_OHT_", dose)
        ),
        "yes",
        "no"
      ),
      levels = c("no", "yes")
    )
  ]

  m[
    ,
    OHT_factor := factor(
      fifelse(
        condition %chin% c(
          paste0("OHT_", dose),
          paste0("DOX_OHT_", dose)
        ),
        "yes",
        "no"
      ),
      levels = c("no", "yes")
    )
  ]

  m[, replicate := factor(replicate)]

  cm <- count_mat[
    ,
    m$sample_id,
    drop = FALSE
  ]

  keep_genes <- rowSums(cm >= 10) >= 2

  cm <- cm[
    keep_genes,
    ,
    drop = FALSE
  ]

  coldata <- data.frame(
    row.names = m$sample_id,
    replicate = m$replicate,
    DOX_factor = m$DOX_factor,
    OHT_factor = m$OHT_factor
  )

  stopifnot(
    identical(
      colnames(cm),
      rownames(coldata)
    )
  )

  dds <- DESeqDataSetFromMatrix(
    countData = cm,
    colData = coldata,
    design = ~ replicate + DOX_factor + OHT_factor +
      DOX_factor:OHT_factor
  )

  dds <- DESeq(dds, quiet = TRUE)

  rn <- resultsNames(dds)

  cat("\n=====", toupper(dose), "DOSE RESULTS NAMES =====\n")
  print(rn)

  interaction_name <- grep(
    "DOX_factor.*OHT_factor|OHT_factor.*DOX_factor",
    rn,
    value = TRUE
  )

  if (length(interaction_name) != 1L) {
    stop(
      "Could not uniquely identify interaction coefficient for ",
      dose,
      " dose. resultsNames: ",
      paste(rn, collapse = ", ")
    )
  }

  dox_name <- grep(
    "^DOX_factor_yes_vs_no$",
    rn,
    value = TRUE
  )

  oht_name <- grep(
    "^OHT_factor_yes_vs_no$",
    rn,
    value = TRUE
  )

  if (length(dox_name) != 1L || length(oht_name) != 1L) {
    stop(
      "Could not identify main-effect coefficients for ",
      dose,
      " dose."
    )
  }

  interaction <- format_result(
    results(
      dds,
      name = interaction_name,
      alpha = 0.05
    ),
    paste0(
      "interaction_",
      dose,
      "_DOXxOHT"
    )
  )

  dox_no_oht <- format_result(
    results(
      dds,
      name = dox_name,
      alpha = 0.05
    ),
    paste0(
      "DOX_vs_control_",
      dose,
      "_factorial"
    )
  )

  oht_no_dox <- format_result(
    results(
      dds,
      name = oht_name,
      alpha = 0.05
    ),
    paste0(
      "OHT_",
      dose,
      "_vs_control_factorial"
    )
  )

  oht_with_dox <- format_result(
    results(
      dds,
      contrast = list(
        c(
          oht_name,
          interaction_name
        )
      ),
      alpha = 0.05
    ),
    paste0(
      "DOX_OHT_",
      dose,
      "_vs_DOX_factorial"
    )
  )

  dox_with_oht <- format_result(
    results(
      dds,
      contrast = list(
        c(
          dox_name,
          interaction_name
        )
      ),
      alpha = 0.05
    ),
    paste0(
      "DOX_OHT_",
      dose,
      "_vs_OHT_",
      dose,
      "_factorial"
    )
  )

  all <- rbindlist(
    list(
      interaction,
      dox_no_oht,
      oht_no_dox,
      oht_with_dox,
      dox_with_oht
    ),
    use.names = TRUE,
    fill = TRUE
  )

  list(
    dds = dds,
    interaction = interaction,
    all = all
  )
}

low <- run_factorial("low")
high <- run_factorial("high")

fwrite(
  low$interaction,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_interaction_low.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  high$interaction,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_interaction_high.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  low$all,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_factorial_low_all_contrasts.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  high$all,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_factorial_high_all_contrasts.tsv.gz"
  ),
  sep = "\t"
)

interaction_all <- rbindlist(
  list(
    low$interaction,
    high$interaction
  ),
  use.names = TRUE,
  fill = TRUE
)

summary_dt <- interaction_all[
  ,
  .(
    genes_tested = .N,
    significant = sum(significant, na.rm = TRUE),
    up = sum(direction == "Up", na.rm = TRUE),
    down = sum(direction == "Down", na.rm = TRUE)
  ),
  by = contrast
]

fwrite(
  summary_dt,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_interaction_summary.tsv"
  ),
  sep = "\t"
)

interaction_compare <- merge(
  low$interaction[
    ,
    .(
      gene_id,
      gene_name,
      low_log2FC = log2FoldChange,
      low_pvalue = pvalue,
      low_padj = padj
    )
  ],
  high$interaction[
    ,
    .(
      gene_id,
      high_log2FC = log2FoldChange,
      high_pvalue = pvalue,
      high_padj = padj
    )
  ],
  by = "gene_id"
)

interaction_compare[
  ,
  concordant_direction :=
    sign(low_log2FC) == sign(high_log2FC)
]

interaction_stats <- data.table(
  metric = c(
    "Pearson_r",
    "Spearman_rho",
    "concordant_direction_percent"
  ),
  value = c(
    cor(
      interaction_compare$low_log2FC,
      interaction_compare$high_log2FC,
      method = "pearson",
      use = "complete.obs"
    ),
    cor(
      interaction_compare$low_log2FC,
      interaction_compare$high_log2FC,
      method = "spearman",
      use = "complete.obs"
    ),
    100 * mean(
      interaction_compare$concordant_direction,
      na.rm = TRUE
    )
  )
)

fwrite(
  interaction_compare,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_low_high_interaction_concordance.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  interaction_stats,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_low_high_interaction_statistics.tsv"
  ),
  sep = "\t"
)

goi <- interaction_all[
  gene_name %in% c(
    "ERG",
    "IKZF1"
  )
]

fwrite(
  goi,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_interaction_ERG_IKZF1.tsv"
  ),
  sep = "\t"
)

cat("\n===== INTERACTION SUMMARY =====\n")
print(summary_dt)

cat("\n===== LOW/HIGH INTERACTION CONCORDANCE =====\n")
print(interaction_stats)

cat("\n===== ERG / IKZF1 INTERACTIONS =====\n")
print(
  goi[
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

cat("\nInteraction analysis complete.\n")
