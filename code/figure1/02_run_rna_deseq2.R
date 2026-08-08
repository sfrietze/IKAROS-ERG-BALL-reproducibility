#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

## ------------------------------------------------------------
## Input and output files
## ------------------------------------------------------------

counts_file <- "data/rna/raw_counts.tsv"
meta_file   <- "data/rna/sample_metadata.tsv"

vst_file <- "data/rna/vst_expression.tsv.gz"
res_file <- "data/rna/deseq2_results.tsv.gz"

source_dir <- "output/figure1/source_data"
log_dir    <- "logs/figure1"

dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

table_file <- file.path(
  source_dir,
  "TableS1_RNA_DESeq2_results.tsv.gz"
)

gsea_file <- file.path(
  source_dir,
  "RNA_DESeq2_GSEA_ranking.tsv.gz"
)

summary_file <- file.path(
  source_dir,
  "RNA_DESeq2_summary.tsv"
)

session_file <- file.path(
  log_dir,
  "RNA_DESeq2_sessionInfo.txt"
)

## ------------------------------------------------------------
## Read raw counts and metadata
## ------------------------------------------------------------

counts_dt <- fread(
  counts_file,
  check.names = FALSE
)

meta <- fread(
  meta_file,
  check.names = FALSE
)

if (!"GeneID" %in% names(counts_dt)) {
  stop("Counts file must contain a GeneID column.")
}

required_meta <- c(
  "sample",
  "cell_line",
  "condition",
  "replicate"
)

missing_meta <- setdiff(
  required_meta,
  names(meta)
)

if (length(missing_meta) > 0) {
  stop(
    "Metadata is missing columns: ",
    paste(missing_meta, collapse = ", ")
  )
}

gene_id <- counts_dt$GeneID

count_mat <- as.matrix(
  counts_dt[, setdiff(names(counts_dt), "GeneID"), with = FALSE]
)

rownames(count_mat) <- gene_id
storage.mode(count_mat) <- "integer"

if (!identical(colnames(count_mat), meta$sample)) {
  stop(
    "Count matrix columns do not match metadata sample order.\n",
    "Counts: ",
    paste(colnames(count_mat), collapse = ", "),
    "\nMetadata: ",
    paste(meta$sample, collapse = ", ")
  )
}

if (anyDuplicated(rownames(count_mat))) {
  stop("Duplicate GeneID values detected in raw count matrix.")
}

if (any(count_mat < 0)) {
  stop("Negative values detected in raw count matrix.")
}

## ------------------------------------------------------------
## Define experimental design
##
## cell_line accounts for baseline differences between MXP5 and
## PDX2. condition estimates the shared IK1-versus-control effect.
##
## No manual gene-count filter is applied. DESeq2 independent
## filtering is retained at its default setting.
## ------------------------------------------------------------

meta[, cell_line := factor(
  cell_line,
  levels = c("MXP5", "PDX2")
)]

meta[, condition := factor(
  condition,
  levels = c("CON", "IK1")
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

## ------------------------------------------------------------
## VST expression matrix for Figure 1B RNA-seq PCA
##
## blind = TRUE makes the PCA transformation independent of the
## experimental design.
## ------------------------------------------------------------

vst_object <- vst(
  dds,
  blind = TRUE
)

vst_mat <- assay(vst_object)

vst_dt <- data.table(
  GeneID = rownames(vst_mat)
)

vst_dt <- cbind(
  vst_dt,
  as.data.table(vst_mat)
)

fwrite(
  vst_dt,
  vst_file,
  sep = "\t"
)

## ------------------------------------------------------------
## Differential expression
##
## Positive log2FoldChange means higher expression in IK1.
## Negative log2FoldChange means lower expression in IK1.
## ------------------------------------------------------------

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
  keep.rownames = "GeneID"
)

## Add current human gene symbols and gene names while retaining
## the original versioned Ensembl identifiers from the count matrix.

res_dt[, EnsemblID := sub("\\.[0-9]+$", "", GeneID)]

annotation_dt <- suppressMessages(
  as.data.table(
    AnnotationDbi::select(
      org.Hs.eg.db,
      keys = unique(res_dt$EnsemblID),
      keytype = "ENSEMBL",
      columns = c("SYMBOL", "GENENAME")
    )
  )
)

annotation_dt <- annotation_dt[
  !is.na(ENSEMBL)
]

annotation_dt[, annotation_score :=
  2L * (!is.na(SYMBOL) & SYMBOL != "") +
  1L * (!is.na(GENENAME) & GENENAME != "")
]

setorder(
  annotation_dt,
  ENSEMBL,
  -annotation_score,
  SYMBOL
)

annotation_dt <- annotation_dt[
  ,
  .SD[1],
  by = ENSEMBL
]

annotation_dt[, annotation_score := NULL]

setnames(
  annotation_dt,
  c("ENSEMBL", "SYMBOL", "GENENAME"),
  c("EnsemblID", "Gene", "GeneName")
)

res_dt[, original_order := .I]

res_dt <- merge(
  res_dt,
  annotation_dt,
  by = "EnsemblID",
  all.x = TRUE,
  sort = FALSE
)

setorder(res_dt, original_order)
res_dt[, original_order := NULL]

res_dt[
  is.na(Gene) | Gene == "",
  Gene := GeneID
]

setcolorder(
  res_dt,
  c(
    "GeneID",
    "EnsemblID",
    "Gene",
    "GeneName",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
  )
)

res_dt[, regulation := fifelse(
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange > 1,
  "Up",
  fifelse(
    !is.na(padj) &
      padj < 0.05 &
      log2FoldChange < -1,
    "Down",
    "NS"
  )
)]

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

## ------------------------------------------------------------
## Ranked list for GSEA
##
## DESeq2 Wald statistic is used as the ranking metric.
## Rows without a finite statistic are removed.
## ------------------------------------------------------------

gsea_dt <- res_dt[
  is.finite(stat) &
    !is.na(Gene) &
    Gene != ""
]

## Collapse duplicate symbols by retaining the transcript/gene row
## with the largest absolute Wald statistic.

gsea_dt[, abs_stat := abs(stat)]

setorder(
  gsea_dt,
  Gene,
  -abs_stat,
  -baseMean
)

gsea_dt <- gsea_dt[
  ,
  .SD[1],
  by = Gene
]

gsea_dt <- gsea_dt[
  ,
  .(
    Gene,
    rank_metric = stat,
    GeneID,
    EnsemblID,
    log2FoldChange,
    padj
  )
]

setorder(
  gsea_dt,
  -rank_metric
)

fwrite(
  gsea_dt,
  gsea_file,
  sep = "\t"
)

## ------------------------------------------------------------
## Analysis summary
## ------------------------------------------------------------

summary_dt <- data.table(
  comparison = "IK1_vs_CON_adjusted_for_cell_line",
  design = "~ cell_line + condition",
  genes_in_count_matrix = nrow(count_mat),
  genes_with_nonzero_baseMean = sum(res_dt$baseMean > 0),
  significant_up = res_dt[regulation == "Up", .N],
  significant_down = res_dt[regulation == "Down", .N],
  significant_total = res_dt[regulation != "NS", .N],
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

cat("\nRNA-seq DESeq2 analysis complete\n")
cat("Design: ~ cell_line + condition\n")
cat("Contrast: IK1 versus CON\n")
cat("Manual count filter: none\n")
cat("Up:", summary_dt$significant_up, "\n")
cat("Down:", summary_dt$significant_down, "\n")
cat("Total:", summary_dt$significant_total, "\n\n")

cat("Written:\n")
cat(" ", vst_file, "\n")
cat(" ", res_file, "\n")
cat(" ", table_file, "\n")
cat(" ", gsea_file, "\n")
cat(" ", summary_file, "\n")
cat(" ", session_file, "\n")
