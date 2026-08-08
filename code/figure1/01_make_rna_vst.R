#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

counts_file <- "data/rna/raw_counts.tsv"
meta_file <- "data/rna/sample_metadata.tsv"
out_file <- "data/rna/vst_expression.tsv.gz"

counts_dt <- fread(counts_file, check.names = FALSE)
meta <- fread(meta_file)

gene_id <- counts_dt[[1]]
count_mat <- as.matrix(counts_dt[, -1])
rownames(count_mat) <- gene_id
storage.mode(count_mat) <- "integer"

stopifnot(identical(colnames(count_mat), meta$sample))

meta[, condition := factor(condition, levels = c("CON", "IK1"))]
meta[, cell_line := factor(cell_line, levels = c("MXP5", "PDX2"))]

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = as.data.frame(meta),
  design = ~ cell_line + condition
)

keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]

vst_mat <- assay(vst(dds, blind = TRUE))

vst_dt <- data.table(
  GeneID = rownames(vst_mat),
  as.data.table(vst_mat)
)

fwrite(vst_dt, out_file, sep = "\t")

cat("Genes retained:", nrow(vst_mat), "\n")
cat("Samples:", ncol(vst_mat), "\n")
cat("Written:", out_file, "\n")
