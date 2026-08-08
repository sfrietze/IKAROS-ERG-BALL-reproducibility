#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

counts_file <- "data/atac/raw_peak_counts.tsv"
meta_file <- "data/atac/atac_samples.tsv"
bed_file <- "data/atac/consensus_peaks.bed"

vst_file <- "data/atac/vst_accessibility.tsv.gz"
res_file <- "data/atac/deseq2_results.tsv.gz"

source_dir <- "output/figure1/source_data"
log_dir <- "logs/figure1"

dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

table_file <- file.path(
  source_dir,
  "TableS2_ATAC_DESeq2_results.tsv.gz"
)

summary_file <- file.path(
  source_dir,
  "ATAC_DESeq2_summary.tsv"
)

session_file <- file.path(
  log_dir,
  "ATAC_DESeq2_sessionInfo.txt"
)

counts_dt <- fread(counts_file, check.names = FALSE)
meta <- fread(meta_file)

bed <- fread(
  bed_file,
  col.names = c(
    "chr",
    "start",
    "end"
  )
)

count_mat <- as.matrix(
  counts_dt[, -"PeakID"]
)

rownames(count_mat) <- counts_dt$PeakID
storage.mode(count_mat) <- "integer"

stopifnot(
  identical(
    colnames(count_mat),
    meta$sample
  )
)

meta[, cell_line := factor(
  cell_line,
  levels = c("MXP5","PDX2")
)]

meta[, condition := factor(
  condition,
  levels = c("CON","IK1")
)]

rownames(meta) <- meta$sample

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = as.data.frame(meta),
  design = ~ cell_line + condition
)

dds <- DESeq(
  dds,
  quiet = TRUE
)

vst_dt <- data.table(
  PeakID = rownames(
    assay(vst(dds, blind = TRUE))
  )
)

vst_dt <- cbind(
  vst_dt,
  as.data.table(
    assay(
      vst(dds, blind = TRUE)
    )
  )
)

fwrite(
  vst_dt,
  vst_file,
  sep = "\t"
)

res <- results(
  dds,
  contrast = c(
    "condition",
    "IK1",
    "CON"
  ),
  alpha = 0.05
)

res_dt <- as.data.table(
  as.data.frame(res),
  keep.rownames = "PeakID"
)

res_dt <- cbind(
  res_dt,
  bed
)

res_dt[, width := end - start]

res_dt[, regulation := fifelse(
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange > 1,
  "Open",
  fifelse(
    !is.na(padj) &
      padj < 0.05 &
      log2FoldChange < -1,
    "Closed",
    "NS"
  )
)]

setcolorder(
  res_dt,
  c(
    "PeakID",
    "chr",
    "start",
    "end",
    "width",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj",
    "regulation"
  )
)

fwrite(
  res_dt,
  res_file,
  sep = "\t"
)

fwrite(
  res_dt,
  table_file,
  sep = "\t"
)

summary_dt <- data.table(
  comparison = "IK1_vs_CON_adjusted_for_cell_line",
  design = "~ cell_line + condition",
  peaks_tested = nrow(res_dt),
  open = res_dt[
    regulation == "Open",
    .N
  ],
  closed = res_dt[
    regulation == "Closed",
    .N
  ],
  total = res_dt[
    regulation != "NS",
    .N
  ],
  padj_threshold = 0.05,
  absolute_log2FC_threshold = 1
)

fwrite(
  summary_dt,
  summary_file,
  sep = "\t"
)

capture.output(
  sessionInfo(),
  file = session_file
)

cat("\nATAC-seq DESeq2 complete\n")
cat("Design: ~ cell_line + condition\n")
cat("Contrast: IK1 versus CON\n")
cat("Open:", summary_dt$open, "\n")
cat("Closed:", summary_dt$closed, "\n")
cat("Total:", summary_dt$total, "\n")
