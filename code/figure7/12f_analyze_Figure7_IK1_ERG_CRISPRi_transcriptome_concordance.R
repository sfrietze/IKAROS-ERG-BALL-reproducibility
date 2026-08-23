#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

outdir <- "output/figure7/source_data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## ------------------------------------------------------------
## Locate input files
## ------------------------------------------------------------

erg_candidates <- c(
  "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_all_results.tsv.gz",
  "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_results.tsv.gz",
  "output/figure7/source_data/Figure7_ERG_CRISPRi_ChIP_gene_integration.tsv.gz"
)

erg_file <- erg_candidates[file.exists(erg_candidates)][1]

if (is.na(erg_file)) {
  stop(
    "Could not locate ERG CRISPRi DESeq2 results. Checked:\n",
    paste(erg_candidates, collapse = "\n")
  )
}

cat("ERG file:\n", erg_file, "\n\n")

erg <- fread(erg_file)

cat("ERG columns:\n")
print(names(erg))

## Restrict integrated table to the pooled CRISPRi contrast if needed
if ("contrast" %in% names(erg)) {
  cat("\nERG contrasts:\n")
  print(unique(erg$contrast))

  if ("ERG_g1_g2_vs_NT1_NT2" %in% erg$contrast) {
    erg <- erg[
      contrast == "ERG_g1_g2_vs_NT1_NT2"
    ]
  }
}

stopifnot(
  all(
    c(
      "gene_name",
      "log2FoldChange",
      "padj"
    ) %in% names(erg)
  )
)

erg <- erg[
  !is.na(gene_name) &
  gene_name != "",
  .(
    gene_name,
    ERG_log2FC = log2FoldChange,
    ERG_padj = padj
  )
]

erg <- unique(
  erg,
  by = "gene_name"
)

## ------------------------------------------------------------
## IK1 DESeq2 result table
## ------------------------------------------------------------

ik1_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_PDX2_IK1_vs_CON_DESeq2.tsv.gz"
)

stopifnot(
  file.exists(ik1_file)
)

cat("\nIK1 file:\n", ik1_file, "\n")

ik1 <- fread(ik1_file)

stopifnot(
  all(
    c(
      "Gene",
      "log2FoldChange",
      "padj"
    ) %in% names(ik1)
  )
)

ik1 <- ik1[
  !is.na(Gene) &
  Gene != "",
  .(
    gene_name = Gene,
    IK1_log2FC = log2FoldChange,
    IK1_padj = padj
  )
]

ik1 <- unique(
  ik1,
  by = "gene_name"
)

## ------------------------------------------------------------
## Merge transcriptomes
## ------------------------------------------------------------

z <- merge(
  ik1,
  erg,
  by = "gene_name",
  all = FALSE
)

z <- z[
  is.finite(IK1_log2FC) &
  is.finite(ERG_log2FC)
]

cat(
  "\nShared genes:",
  nrow(z),
  "\n"
)

## ------------------------------------------------------------
## Significance definitions
##
## Same threshold used in our Figure 7 analyses:
## FDR < 0.05 and |log2FC| > 1
## ------------------------------------------------------------

z[
  ,
  IK1_sig :=
    !is.na(IK1_padj) &
    IK1_padj < 0.05 &
    abs(IK1_log2FC) > 1
]

z[
  ,
  ERG_sig :=
    !is.na(ERG_padj) &
    ERG_padj < 0.05 &
    abs(ERG_log2FC) > 1
]

z[
  ,
  IK1_class := fifelse(
    IK1_sig & IK1_log2FC > 0,
    "Up",
    fifelse(
      IK1_sig & IK1_log2FC < 0,
      "Down",
      "Not significant"
    )
  )
]

z[
  ,
  ERG_class := fifelse(
    ERG_sig & ERG_log2FC > 0,
    "Up",
    fifelse(
      ERG_sig & ERG_log2FC < 0,
      "Down",
      "Not significant"
    )
  )
]

z[
  ,
  concordant_direction :=
    sign(IK1_log2FC) ==
    sign(ERG_log2FC)
]

z[
  ,
  both_sig :=
    IK1_sig &
    ERG_sig
]

z[
  ,
  both_down :=
    IK1_class == "Down" &
    ERG_class == "Down"
]

z[
  ,
  both_up :=
    IK1_class == "Up" &
    ERG_class == "Up"
]

z[
  ,
  opposite_sig :=
    both_sig &
    sign(IK1_log2FC) !=
    sign(ERG_log2FC)
]

## ------------------------------------------------------------
## Continuous transcriptome-wide concordance
## ------------------------------------------------------------

pearson <- cor.test(
  z$IK1_log2FC,
  z$ERG_log2FC,
  method = "pearson"
)

spearman <- cor.test(
  z$IK1_log2FC,
  z$ERG_log2FC,
  method = "spearman",
  exact = FALSE
)

cor_dt <- data.table(
  metric = c(
    "Pearson_r",
    "Spearman_rho",
    "same_direction_percent"
  ),
  value = c(
    unname(pearson$estimate),
    unname(spearman$estimate),
    100 * mean(
      z$concordant_direction,
      na.rm = TRUE
    )
  ),
  pvalue = c(
    pearson$p.value,
    spearman$p.value,
    NA_real_
  )
)

## ------------------------------------------------------------
## DEG cross-tabulation
## ------------------------------------------------------------

deg_table <- z[
  ,
  .N,
  by = .(
    IK1_class,
    ERG_class
  )
][
  order(
    IK1_class,
    ERG_class
  )
]

## ------------------------------------------------------------
## Fisher test:
## Are IK1-down genes enriched among ERG-down genes?
## ------------------------------------------------------------

ik1_down <- z$IK1_class == "Down"
erg_down <- z$ERG_class == "Down"

tab_down <- matrix(
  c(
    sum(ik1_down & erg_down),
    sum(!ik1_down & erg_down),
    sum(ik1_down & !erg_down),
    sum(!ik1_down & !erg_down)
  ),
  nrow = 2,
  byrow = TRUE,
  dimnames = list(
    ERG_CRISPRi = c(
      "Down",
      "Not_down"
    ),
    IK1 = c(
      "Down",
      "Not_down"
    )
  )
)

ft_down <- fisher.test(
  tab_down,
  alternative = "greater"
)

down_enrichment <- data.table(
  comparison =
    "IK1_down_enrichment_among_ERG_CRISPRi_down",
  both_down =
    sum(ik1_down & erg_down),
  ERG_down_total =
    sum(erg_down),
  IK1_down_total =
    sum(ik1_down),
  shared_genes =
    nrow(z),
  odds_ratio =
    unname(ft_down$estimate),
  conf_low =
    ft_down$conf.int[1],
  conf_high =
    ft_down$conf.int[2],
  pvalue =
    ft_down$p.value
)

## Also test UP convergence
ik1_up <- z$IK1_class == "Up"
erg_up <- z$ERG_class == "Up"

tab_up <- matrix(
  c(
    sum(ik1_up & erg_up),
    sum(!ik1_up & erg_up),
    sum(ik1_up & !erg_up),
    sum(!ik1_up & !erg_up)
  ),
  nrow = 2,
  byrow = TRUE
)

ft_up <- fisher.test(
  tab_up,
  alternative = "greater"
)

up_enrichment <- data.table(
  comparison =
    "IK1_up_enrichment_among_ERG_CRISPRi_up",
  both_up =
    sum(ik1_up & erg_up),
  ERG_up_total =
    sum(erg_up),
  IK1_up_total =
    sum(ik1_up),
  shared_genes =
    nrow(z),
  odds_ratio =
    unname(ft_up$estimate),
  conf_low =
    ft_up$conf.int[1],
  conf_high =
    ft_up$conf.int[2],
  pvalue =
    ft_up$p.value
)

## ------------------------------------------------------------
## Summary
## ------------------------------------------------------------

summary_dt <- data.table(
  metric = c(
    "shared_genes",
    "IK1_DEGs",
    "IK1_down",
    "IK1_up",
    "ERG_CRISPRi_DEGs",
    "ERG_CRISPRi_down",
    "ERG_CRISPRi_up",
    "both_significant",
    "both_down",
    "both_up",
    "opposite_significant"
  ),
  value = c(
    nrow(z),
    sum(z$IK1_sig),
    sum(z$IK1_class == "Down"),
    sum(z$IK1_class == "Up"),
    sum(z$ERG_sig),
    sum(z$ERG_class == "Down"),
    sum(z$ERG_class == "Up"),
    sum(z$both_sig),
    sum(z$both_down),
    sum(z$both_up),
    sum(z$opposite_sig)
  )
)

## ------------------------------------------------------------
## Ranked concordant gene tables
## ------------------------------------------------------------

both_down_dt <- z[
  both_down == TRUE
][
  order(
    IK1_padj + ERG_padj,
    IK1_log2FC + ERG_log2FC
  )
]

both_up_dt <- z[
  both_up == TRUE
][
  order(
    IK1_padj + ERG_padj,
    -(IK1_log2FC + ERG_log2FC)
  )
]

both_sig_dt <- z[
  both_sig == TRUE
][
  order(
    IK1_padj + ERG_padj
  )
]

## ------------------------------------------------------------
## Write everything before plotting anything
## ------------------------------------------------------------

fwrite(
  z,
  file.path(
    outdir,
    "Figure7_IK1_ERG_CRISPRi_transcriptome_concordance.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    outdir,
    "Figure7_IK1_ERG_CRISPRi_concordance_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  cor_dt,
  file.path(
    outdir,
    "Figure7_IK1_ERG_CRISPRi_concordance_correlations.tsv"
  ),
  sep = "\t"
)

fwrite(
  deg_table,
  file.path(
    outdir,
    "Figure7_IK1_ERG_CRISPRi_DEG_crossclassification.tsv"
  ),
  sep = "\t"
)

fwrite(
  down_enrichment,
  file.path(
    outdir,
    "Figure7_IK1_ERG_CRISPRi_down_overlap_enrichment.tsv"
  ),
  sep = "\t"
)

fwrite(
  up_enrichment,
  file.path(
    outdir,
    "Figure7_IK1_ERG_CRISPRi_up_overlap_enrichment.tsv"
  ),
  sep = "\t"
)

fwrite(
  both_down_dt,
  file.path(
    outdir,
    "Figure7_IK1_ERG_CRISPRi_both_down_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  both_up_dt,
  file.path(
    outdir,
    "Figure7_IK1_ERG_CRISPRi_both_up_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  both_sig_dt,
  file.path(
    outdir,
    "Figure7_IK1_ERG_CRISPRi_both_significant_genes.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Console inspection
## ------------------------------------------------------------

cat("\n===== CONCORDANCE SUMMARY =====\n")
print(summary_dt)

cat("\n===== TRANSCRIPTOME-WIDE CORRELATION =====\n")
print(cor_dt)

cat("\n===== DEG CROSS-CLASSIFICATION =====\n")
print(deg_table)

cat("\n===== DOWN/DOWN ENRICHMENT =====\n")
print(down_enrichment)

cat("\n===== UP/UP ENRICHMENT =====\n")
print(up_enrichment)

cat("\n===== BOTH-DOWN GENES =====\n")
print(
  both_down_dt[
    ,
    .(
      gene_name,
      IK1_log2FC,
      IK1_padj,
      ERG_log2FC,
      ERG_padj
    )
  ]
)

cat("\n===== SELECT GENES =====\n")

genes_interest <- c(
  "ITGA6",
  "IL7R",
  "CD34",
  "ERG",
  "IKZF1"
)

print(
  z[
    gene_name %in% genes_interest,
    .(
      gene_name,
      IK1_log2FC,
      IK1_padj,
      IK1_class,
      ERG_log2FC,
      ERG_padj,
      ERG_class
    )
  ][
    order(
      match(
        gene_name,
        genes_interest
      )
    )
  ]
)

cat("\n12f transcriptome concordance analysis complete.\n")
