#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

outdir <- "output/figure7/source_data"

concordance_file <- file.path(
  outdir,
  "Figure7_IK1_ERG_CRISPRi_transcriptome_concordance.tsv.gz"
)

low_file <- file.path(
  outdir,
  "Figure7_ERG_rescue_DESeq2_DOX_OHT_low_vs_DOX.tsv.gz"
)

high_file <- file.path(
  outdir,
  "Figure7_ERG_rescue_DESeq2_DOX_OHT_high_vs_DOX.tsv.gz"
)

stopifnot(
  file.exists(concordance_file),
  file.exists(low_file),
  file.exists(high_file)
)

x <- fread(concordance_file)
low <- fread(low_file)
high <- fread(high_file)

stopifnot(
  all(c(
    "gene_name",
    "IK1_log2FC",
    "IK1_padj",
    "ERG_log2FC",
    "ERG_padj",
    "IK1_class",
    "ERG_class",
    "both_down"
  ) %in% names(x))
)

get_gene_col <- function(z) {
  if ("gene_name" %in% names(z)) return("gene_name")
  if ("Gene" %in% names(z)) return("Gene")
  if ("gene" %in% names(z)) return("gene")
  stop("No gene-symbol column found.")
}

low_gene <- get_gene_col(low)
high_gene <- get_gene_col(high)

stopifnot(
  all(c("log2FoldChange", "padj") %in% names(low)),
  all(c("log2FoldChange", "padj") %in% names(high))
)

low <- low[
  ,
  .(
    gene_name = as.character(get(low_gene)),
    rescue_low_log2FC = as.numeric(log2FoldChange),
    rescue_low_padj = as.numeric(padj)
  )
]

high <- high[
  ,
  .(
    gene_name = as.character(get(high_gene)),
    rescue_high_log2FC = as.numeric(log2FoldChange),
    rescue_high_padj = as.numeric(padj)
  )
]

low <- unique(
  low[!is.na(gene_name) & gene_name != ""],
  by = "gene_name"
)

high <- unique(
  high[!is.na(gene_name) & gene_name != ""],
  by = "gene_name"
)

z <- merge(
  x,
  low,
  by = "gene_name",
  all = FALSE
)

z <- merge(
  z,
  high,
  by = "gene_name",
  all = FALSE
)

z[
  ,
  module := fifelse(
    both_down,
    "ERG-dependent IK1-down",
    fifelse(
      IK1_class == "Down",
      "Other IK1-down",
      "Other"
    )
  )
]

d <- z[
  module %in% c(
    "ERG-dependent IK1-down",
    "Other IK1-down"
  )
]

summary_dt <- d[
  ,
  .(
    N = .N,
    median_IK1_log2FC = median(IK1_log2FC, na.rm = TRUE),
    median_ERG_log2FC = median(ERG_log2FC, na.rm = TRUE),
    median_rescue_low_log2FC =
      median(rescue_low_log2FC, na.rm = TRUE),
    mean_rescue_low_log2FC =
      mean(rescue_low_log2FC, na.rm = TRUE),
    low_positive_n =
      sum(rescue_low_log2FC > 0, na.rm = TRUE),
    low_positive_percent =
      100 * mean(rescue_low_log2FC > 0, na.rm = TRUE),
    median_rescue_high_log2FC =
      median(rescue_high_log2FC, na.rm = TRUE),
    mean_rescue_high_log2FC =
      mean(rescue_high_log2FC, na.rm = TRUE),
    high_positive_n =
      sum(rescue_high_log2FC > 0, na.rm = TRUE),
    high_positive_percent =
      100 * mean(rescue_high_log2FC > 0, na.rm = TRUE)
  ),
  by = module
]

run_wilcox <- function(col, dose) {

  a <- d[
    module == "ERG-dependent IK1-down",
    get(col)
  ]

  b <- d[
    module == "Other IK1-down",
    get(col)
  ]

  a <- a[is.finite(a)]
  b <- b[is.finite(b)]

  w1 <- wilcox.test(
    a,
    b,
    alternative = "greater",
    exact = FALSE
  )

  w2 <- wilcox.test(
    a,
    b,
    alternative = "two.sided",
    exact = FALSE
  )

  data.table(
    dose = dose,
    n_ERG_dependent = length(a),
    n_other_IK1_down = length(b),
    median_ERG_dependent = median(a),
    median_other_IK1_down = median(b),
    median_difference = median(a) - median(b),
    pvalue_one_sided = w1$p.value,
    pvalue_two_sided = w2$p.value
  )
}

wilcox_dt <- rbindlist(
  list(
    run_wilcox(
      "rescue_low_log2FC",
      "low"
    ),
    run_wilcox(
      "rescue_high_log2FC",
      "high"
    )
  )
)

wilcox_dt[
  ,
  FDR_one_sided :=
    p.adjust(
      pvalue_one_sided,
      method = "BH"
    )
]

wilcox_dt[
  ,
  FDR_two_sided :=
    p.adjust(
      pvalue_two_sided,
      method = "BH"
    )
]

run_fisher <- function(col, dose) {

  q <- d[
    is.finite(get(col))
  ]

  q[
    ,
    positive_rescue := get(col) > 0
  ]

  a <- sum(
    q$module == "ERG-dependent IK1-down" &
      q$positive_rescue
  )

  b <- sum(
    q$module == "ERG-dependent IK1-down" &
      !q$positive_rescue
  )

  c <- sum(
    q$module == "Other IK1-down" &
      q$positive_rescue
  )

  dd <- sum(
    q$module == "Other IK1-down" &
      !q$positive_rescue
  )

  ft <- fisher.test(
    matrix(
      c(a, b, c, dd),
      nrow = 2,
      byrow = TRUE
    ),
    alternative = "greater"
  )

  data.table(
    dose = dose,
    ERG_dependent_positive = a,
    ERG_dependent_total = a + b,
    other_positive = c,
    other_total = c + dd,
    ERG_dependent_positive_percent =
      100 * a / (a + b),
    other_positive_percent =
      100 * c / (c + dd),
    odds_ratio = unname(ft$estimate),
    conf_low = ft$conf.int[1],
    conf_high = ft$conf.int[2],
    pvalue = ft$p.value
  )
}

fisher_dt <- rbindlist(
  list(
    run_fisher(
      "rescue_low_log2FC",
      "low"
    ),
    run_fisher(
      "rescue_high_log2FC",
      "high"
    )
  )
)

fisher_dt[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

module_genes <- z[
  module == "ERG-dependent IK1-down",
  .(
    gene_name,
    IK1_log2FC,
    IK1_padj,
    ERG_log2FC,
    ERG_padj,
    rescue_low_log2FC,
    rescue_low_padj,
    rescue_low_positive =
      rescue_low_log2FC > 0,
    rescue_high_log2FC,
    rescue_high_padj,
    rescue_high_positive =
      rescue_high_log2FC > 0
  )
]

setorder(
  module_genes,
  IK1_log2FC
)

selected_genes <- c(
  "ERG",
  "CD34",
  "ITGA6",
  "IL7R",
  "CCND2",
  "IL6R",
  "INPP4B",
  "CSF1R"
)

selected <- z[
  gene_name %in% selected_genes,
  .(
    gene_name,
    IK1_log2FC,
    IK1_padj,
    IK1_class,
    ERG_log2FC,
    ERG_padj,
    ERG_class,
    module,
    rescue_low_log2FC,
    rescue_low_padj,
    rescue_high_log2FC,
    rescue_high_padj
  )
]

selected[
  ,
  sort_order :=
    match(
      gene_name,
      selected_genes
    )
]

setorder(
  selected,
  sort_order
)

selected[
  ,
  sort_order := NULL
]

fwrite(
  summary_dt,
  file.path(
    outdir,
    "Figure7_ERG_rescue_ERG_dependent_IK1_module_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  wilcox_dt,
  file.path(
    outdir,
    "Figure7_ERG_rescue_ERG_dependent_IK1_module_Wilcoxon.tsv"
  ),
  sep = "\t"
)

fwrite(
  fisher_dt,
  file.path(
    outdir,
    "Figure7_ERG_rescue_ERG_dependent_IK1_module_directional_enrichment.tsv"
  ),
  sep = "\t"
)

fwrite(
  module_genes,
  file.path(
    outdir,
    "Figure7_ERG_rescue_ERG_dependent_IK1_down_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  selected,
  file.path(
    outdir,
    "Figure7_ERG_rescue_selected_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  z,
  file.path(
    outdir,
    "Figure7_IK1_ERG_CRISPRi_ERG_rescue_integration.tsv.gz"
  ),
  sep = "\t"
)

cat("\n===== SHARED THREE-EXPERIMENT GENES =====\n")
cat(nrow(z), "\n")

cat("\n===== ERG-DEPENDENT IK1-DOWN MODULE =====\n")
cat(nrow(module_genes), "genes\n")

cat("\n===== RESCUE SUMMARY =====\n")
print(summary_dt)

cat("\n===== WILCOXON TESTS =====\n")
print(wilcox_dt)

cat("\n===== DIRECTIONAL RESCUE ENRICHMENT =====\n")
print(fisher_dt)

cat("\n===== SELECTED GENES =====\n")
print(selected)

cat("\n12g ERG rescue module analysis complete.\n")
