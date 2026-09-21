#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

counts_file <- "data/atac/raw_peak_counts.tsv"
metadata_file <- "data/atac/atac_samples.tsv"
out_dir <- "output/figure4_chromatin/derived"
source_dir <- "output/figure4_chromatin/source_data"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

counts_dt <- fread(counts_file)
meta <- fread(metadata_file)

stopifnot(
  "PeakID" %in% names(counts_dt),
  all(c("sample", "cell_line", "condition", "replicate") %in% names(meta))
)

mx_meta <- meta[cell_line == "MXP5"]
mx_meta[, condition := factor(condition, levels = c("CON", "IK1"))]

stopifnot(
  nrow(mx_meta) == 4L,
  all(mx_meta$sample %in% names(counts_dt))
)

samples <- mx_meta$sample

count_matrix <- data.matrix(
  as.data.frame(counts_dt[, ..samples])
)

rownames(count_matrix) <- counts_dt$PeakID
colnames(count_matrix) <- samples
storage.mode(count_matrix) <- "integer"

stopifnot(
  nrow(count_matrix) == nrow(counts_dt),
  identical(colnames(count_matrix), mx_meta$sample)
)

coldata <- data.frame(
  condition = mx_meta$condition,
  row.names = mx_meta$sample
)

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = coldata,
  design = ~ condition
)

dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c("condition", "IK1", "CON")
)

res_dt <- as.data.table(
  as.data.frame(res),
  keep.rownames = "PeakID"
)

coords <- tstrsplit(res_dt$PeakID, "[:-]")

res_dt[, `:=`(
  chr = coords[[1]],
  start = as.integer(coords[[2]]),
  end = as.integer(coords[[3]])
)]

setcolorder(
  res_dt,
  c(
    "PeakID",
    "chr",
    "start",
    "end",
    setdiff(
      names(res_dt),
      c("PeakID", "chr", "start", "end")
    )
  )
)

res_dt[, regulation := fifelse(
  !is.na(padj) & padj < 0.05 & log2FoldChange > 1,
  "Open",
  fifelse(
    !is.na(padj) & padj < 0.05 & log2FoldChange < -1,
    "Closed",
    "NS"
  )
)]

sig <- res_dt[
  !is.na(padj) &
    padj < 0.05 &
    abs(log2FoldChange) > 1
]

setorder(res_dt, padj, na.last = TRUE)
setorder(sig, padj)

fwrite(
  res_dt,
  file.path(out_dir, "Figure4_MXP5_ATAC_DESeq2_results.tsv.gz"),
  sep = "\t"
)

fwrite(
  sig,
  file.path(source_dir, "Figure4_MXP5_DARs.tsv"),
  sep = "\t"
)

norm <- as.data.table(
  counts(dds, normalized = TRUE),
  keep.rownames = "PeakID"
)

fwrite(
  norm,
  file.path(out_dir, "Figure4_MXP5_ATAC_normalized_counts.tsv.gz"),
  sep = "\t"
)

cat("MXP5 ATAC peaks tested:", nrow(res_dt), "\n")
cat("Significant DARs:", nrow(sig), "\n")
cat("Open:", sum(sig$log2FoldChange > 0), "\n")
cat("Closed:", sum(sig$log2FoldChange < 0), "\n")
