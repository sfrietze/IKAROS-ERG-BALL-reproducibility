#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

## Files

CLASS_FILE <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

CHIP_FILE <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_CRISPRi_ChIP_gene_integration.tsv.gz"
)

OUTDIR <- "output/figure7/final/source_data"
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

## Read

cls  <- fread(CLASS_FILE)
chip <- fread(CHIP_FILE)

cat("\n===== CHIP COLUMNS =====\n")
print(names(chip))

## Determine gene-symbol column safely
gene_col <- intersect(
  c("gene_name", "Gene", "gene_symbol", "symbol"),
  names(chip)
)[1]

if (is.na(gene_col))
  stop("Cannot identify gene-symbol column in ChIP table")

setnames(chip, gene_col, "gene_name")

## One ChIP row per gene should already exist, but protect against
## accidental duplicates.
chip <- unique(chip, by = "gene_name")

## 120 concordant IK1 / ERG genes

x <- cls[
  IK1_ERG_class %chin% c(
    "Concordant down",
    "Concordant up"
  )
]

stopifnot(nrow(x) == 120)

x[, direction := fifelse(
  IK1_ERG_class == "Concordant down",
  "Shared down",
  "Shared up"
)]

x[, rescue_status := fifelse(
  rescue_high_expected,
  "Rescued",
  "Not rescued"
)]

x[, gene_class := paste(direction, rescue_status, sep = " / ")]

## Add ERG ChIP information

keep <- intersect(
  c(
    "gene_name",
    "ERG_bound",
    "n_ERG_peaks",
    "ERG_shared",
    "ERG_CON_specific",
    "ERG_IK1_specific"
  ),
  names(chip)
)

cat("\n===== CHIP VARIABLES USED =====\n")
print(keep)

x <- merge(
  x,
  chip[, ..keep],
  by = "gene_name",
  all.x = TRUE
)

## Missing ChIP annotation = no assigned ERG peak
if ("ERG_bound" %in% names(x))
  x[is.na(ERG_bound), ERG_bound := FALSE]

if ("n_ERG_peaks" %in% names(x))
  x[is.na(n_ERG_peaks), n_ERG_peaks := 0L]

for (v in intersect(
  c("ERG_shared", "ERG_CON_specific", "ERG_IK1_specific"),
  names(x)
)) {
  set(x, which(is.na(x[[v]])), v, FALSE)
}

## Summary

summary <- x[
  ,
  .(
    N = as.integer(.N),
    ERG_bound_N = as.integer(sum(ERG_bound)),
    ERG_bound_percent = as.numeric(100 * mean(ERG_bound)),
    median_ERG_peaks = as.numeric(median(n_ERG_peaks)),
    mean_ERG_peaks = as.numeric(mean(n_ERG_peaks))
  ),
  by = .(direction, rescue_status)
]

cat("\n===== ERG BINDING IN 120 CONCORDANT GENES =====\n")
print(summary)

## Primary test:
## rescued vs non-rescued among all 120 concordant genes

tab <- table(
  Rescued = x$rescue_status == "Rescued",
  ERG_bound = x$ERG_bound
)

cat("\n===== RESCUED x ERG-BOUND =====\n")
print(tab)

ft <- fisher.test(tab)

stats <- data.table(
  comparison = "Rescued vs not rescued among 120 concordant genes",
  rescued_N = sum(x$rescue_status == "Rescued"),
  not_rescued_N = sum(x$rescue_status == "Not rescued"),
  rescued_ERG_bound = sum(
    x$rescue_status == "Rescued" & x$ERG_bound
  ),
  not_rescued_ERG_bound = sum(
    x$rescue_status == "Not rescued" & x$ERG_bound
  ),
  odds_ratio = unname(ft$estimate),
  conf_low = ft$conf.int[1],
  conf_high = ft$conf.int[2],
  fisher_p = ft$p.value
)

cat("\n===== PRIMARY FISHER TEST =====\n")
print(stats)

## Direction-specific Fisher tests

direction_stats <- rbindlist(
  lapply(c("Shared down", "Shared up"), function(dd) {

    z <- x[direction == dd]

    tt <- table(
      Rescued = z$rescue_status == "Rescued",
      ERG_bound = z$ERG_bound
    )

    f <- fisher.test(tt)

    data.table(
      direction = dd,
      N = nrow(z),
      rescued_N = sum(z$rescue_status == "Rescued"),
      not_rescued_N = sum(z$rescue_status == "Not rescued"),
      rescued_ERG_bound = sum(
        z$rescue_status == "Rescued" & z$ERG_bound
      ),
      not_rescued_ERG_bound = sum(
        z$rescue_status == "Not rescued" & z$ERG_bound
      ),
      odds_ratio = unname(f$estimate),
      conf_low = f$conf.int[1],
      conf_high = f$conf.int[2],
      fisher_p = f$p.value
    )
  })
)

cat("\n===== DIRECTION-SPECIFIC TESTS =====\n")
print(direction_stats)

## The actual 38 rescued genes

rescued38 <- x[
  rescue_status == "Rescued"
][
  order(direction, ERG_log2FC)
]

cat("\n===== 38 RESCUED CONCORDANT GENES =====\n")

print(
  rescued38[
    ,
    .(
      gene_name,
      direction,
      IK1_log2FC,
      ERG_log2FC,
      rescue_high_log2FC,
      ERG_bound,
      n_ERG_peaks
    )
  ]
)

cat("\nERG-bound among 38:",
    sum(rescued38$ERG_bound),
    "/",
    nrow(rescued38),
    sprintf(
      "(%.1f%%)\n",
      100 * mean(rescued38$ERG_bound)
    )
)

## Write

fwrite(
  rescued38,
  file.path(
    OUTDIR,
    "Figure7_38_rescued_concordant_genes_ERG_binding.tsv"
  ),
  sep = "\t"
)

fwrite(
  x,
  file.path(
    OUTDIR,
    "Figure7_120_concordant_genes_ERG_binding.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary,
  file.path(
    OUTDIR,
    "Figure7_120_concordant_ERG_binding_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  stats,
  file.path(
    OUTDIR,
    "Figure7_120_concordant_ERG_binding_Fisher.tsv"
  ),
  sep = "\t"
)

fwrite(
  direction_stats,
  file.path(
    OUTDIR,
    "Figure7_120_concordant_ERG_binding_direction_Fisher.tsv"
  ),
  sep = "\t"
)

cat("\nWritten outputs to:", OUTDIR, "\n")
