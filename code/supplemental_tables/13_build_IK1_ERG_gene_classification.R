#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

concordance_file <- paste0(
  "output/figure8/source_data/",
  "Figure7_IK1_ERG_CRISPRi_transcriptome_concordance.tsv.gz"
)
low_file <- paste0(
  "output/figure8/source_data/",
  "Figure7_ERG_rescue_DESeq2_DOX_OHT_low_vs_DOX.tsv.gz"
)
high_file <- paste0(
  "output/figure8/source_data/",
  "Figure7_ERG_rescue_DESeq2_DOX_OHT_high_vs_DOX.tsv.gz"
)
outfile <- paste0(
  "output/supplemental_tables/",
  "Table_S13_IK1_ERG_gene_classification.tsv.gz"
)

stopifnot(
  file.exists(concordance_file),
  file.exists(low_file),
  file.exists(high_file)
)

x <- fread(concordance_file)
low <- fread(low_file)
high <- fread(high_file)

required <- c(
  "gene_name",
  "IK1_log2FC",
  "IK1_padj",
  "ERG_log2FC",
  "ERG_padj"
)
stopifnot(all(required %in% names(x)))

get_gene_col <- function(z) {
  for (candidate in c("gene_name", "Gene", "gene")) {
    if (candidate %in% names(z)) return(candidate)
  }
  stop("No gene-symbol column found.")
}

prepare_rescue <- function(z, prefix) {
  gene_col <- get_gene_col(z)
  stopifnot(all(c("log2FoldChange", "padj") %in% names(z)))

  out <- z[, .(
    gene_name = as.character(get(gene_col)),
    log2FC = as.numeric(log2FoldChange),
    padj = as.numeric(padj)
  )]

  out <- unique(
    out[!is.na(gene_name) & gene_name != ""],
    by = "gene_name"
  )

  setnames(
    out,
    c("log2FC", "padj"),
    paste0(prefix, c("_log2FC", "_padj"))
  )
  out
}

low <- prepare_rescue(low, "rescue_low")
high <- prepare_rescue(high, "rescue_high")

## Left joins preserve all genes in the IK1/ERG concordance analysis.
d <- merge(x, low, by = "gene_name", all.x = TRUE)
d <- merge(d, high, by = "gene_name", all.x = TRUE)

d[, IK1_direction := fcase(
  !is.na(IK1_padj) & IK1_padj < 0.05 &
    !is.na(IK1_log2FC) & IK1_log2FC < -1, "Down",
  !is.na(IK1_padj) & IK1_padj < 0.05 &
    !is.na(IK1_log2FC) & IK1_log2FC > 1, "Up",
  default = "NS"
)]

d[, ERG_direction := fcase(
  !is.na(ERG_padj) & ERG_padj < 0.05 &
    !is.na(ERG_log2FC) & ERG_log2FC < -1, "Down",
  !is.na(ERG_padj) & ERG_padj < 0.05 &
    !is.na(ERG_log2FC) & ERG_log2FC > 1, "Up",
  default = "NS"
)]

d[, IK1_ERG_class := fcase(
  IK1_direction == "Down" & ERG_direction == "Down",
  "Concordant down",
  IK1_direction == "Up" & ERG_direction == "Up",
  "Concordant up",
  IK1_direction == "Down" & ERG_direction == "Up",
  "Opposite: IK1 down / ERG up",
  IK1_direction == "Up" & ERG_direction == "Down",
  "Opposite: IK1 up / ERG down",
  IK1_direction != "NS" & ERG_direction == "NS",
  "IK1-specific",
  IK1_direction == "NS" & ERG_direction != "NS",
  "ERG-specific",
  default = "Neither"
)]

d[, rescue_low_expected :=
  !is.na(rescue_low_padj) &
  rescue_low_padj < 0.05 &
  (
    (ERG_direction == "Down" & rescue_low_log2FC > 0) |
    (ERG_direction == "Up" & rescue_low_log2FC < 0)
  )
]

d[, rescue_high_expected :=
  !is.na(rescue_high_padj) &
  rescue_high_padj < 0.05 &
  (
    (ERG_direction == "Down" & rescue_high_log2FC > 0) |
    (ERG_direction == "Up" & rescue_high_log2FC < 0)
  )
]

d[, rescue_class := fcase(
  rescue_low_expected & rescue_high_expected,
  "Rescued at both doses",
  !rescue_low_expected & rescue_high_expected,
  "Rescued at high dose only",
  rescue_low_expected & !rescue_high_expected,
  "Rescued at low dose only",
  default = "No significant expected rescue"
)]

d[, mechanistic_class := fcase(
  IK1_ERG_class == "Concordant down" & rescue_high_expected,
  "IK1 down / ERG loss down / ERG rescue up",
  IK1_ERG_class == "Concordant up" & rescue_high_expected,
  "IK1 up / ERG loss up / ERG rescue down",
  IK1_ERG_class == "ERG-specific" &
    ERG_direction == "Down" & rescue_high_expected,
  "ERG-specific down / rescued up",
  IK1_ERG_class == "ERG-specific" &
    ERG_direction == "Up" & rescue_high_expected,
  "ERG-specific up / rescued down",
  IK1_ERG_class == "Opposite: IK1 down / ERG up" &
    rescue_high_expected,
  "Opposite IK1 down / ERG up / rescued down",
  IK1_ERG_class == "Opposite: IK1 up / ERG down" &
    rescue_high_expected,
  "Opposite IK1 up / ERG down / rescued up",
  default = "Other"
)]

keep <- c(
  "gene_name",
  "IK1_log2FC",
  "IK1_padj",
  "ERG_log2FC",
  "ERG_padj",
  "IK1_direction",
  "ERG_direction",
  "IK1_ERG_class",
  "rescue_low_log2FC",
  "rescue_low_padj",
  "rescue_high_log2FC",
  "rescue_high_padj",
  "rescue_low_expected",
  "rescue_high_expected",
  "rescue_class",
  "mechanistic_class"
)

out <- d[, ..keep]

stopifnot(
  nrow(out) == 11630L,
  !anyDuplicated(out$gene_name),
  out[IK1_ERG_class == "Concordant down", .N] == 85L,
  out[IK1_ERG_class == "Concordant up", .N] == 36L,
  out[grepl("^Opposite:", IK1_ERG_class), .N] == 22L
)

dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
fwrite(out, outfile, sep = "\t", compress = "gzip")

cat("Table S13 created successfully\n")
print(out[, .N, by = IK1_ERG_class][order(-N)])
cat("Total rows:", nrow(out), "\n")
cat("Saved:", outfile, "\n")
