#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

counts_file <- "data/rna/raw_counts.tsv"
metadata_file <- "data/rna/sample_metadata.tsv"

gene_coord_file <-
  "output/figure4_chromatin/derived/gencode.v36_gene_coordinates.tsv"

out_dir <- "output/figure4_chromatin/derived"
source_dir <- "output/figure4_chromatin/source_data"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Load canonical repo inputs
# ------------------------------------------------------------

counts <- fread(counts_file)
meta <- fread(metadata_file)
genes <- fread(gene_coord_file)

stopifnot(
  "GeneID" %in% names(counts),
  all(c("sample", "cell_line", "condition") %in% names(meta)),
  all(c("gene_id", "gene_name") %in% names(genes))
)

# ------------------------------------------------------------
# GENCODE v36 Ensembl -> gene symbol mapping
# 1. remove Ensembl version
# 2. remove empty gene names
# 3. retain first mapping per Ensembl ID
# ------------------------------------------------------------

genes[, ensembl_gene_id := sub("\\..*$", "", gene_id)]

gene_map <- unique(
  genes[
    !is.na(gene_name) &
    gene_name != "",
    .(ensembl_gene_id, gene_name)
  ],
  by = "ensembl_gene_id"
)

# ------------------------------------------------------------
# MXP5 samples only
# ------------------------------------------------------------

mx_meta <- meta[
  cell_line == "MXP5"
]

mx_meta[, condition := factor(
  condition,
  levels = c("CON", "IK1")
)]

stopifnot(
  nrow(mx_meta) == 4L,
  all(mx_meta$sample %in% names(counts))
)

# ------------------------------------------------------------
# Map raw Ensembl counts to gene symbols
# ------------------------------------------------------------

counts[, ensembl_gene_id := sub("\\..*$", "", GeneID)]

mapped <- merge(
  gene_map,
  counts,
  by = "ensembl_gene_id",
  all = FALSE
)

# Sum counts for duplicated gene symbols.
gene_counts <- mapped[
  ,
  lapply(.SD, sum, na.rm = TRUE),
  by = gene_name,
  .SDcols = mx_meta$sample
]

samples <- mx_meta$sample

count_df <- as.data.frame(
  gene_counts[
    ,
    ..samples
  ]
)

count_matrix <- data.matrix(count_df)

cat(
  "gene_counts rows:", nrow(gene_counts), "\n",
  "count_matrix dimensions:",
  paste(dim(count_matrix), collapse = " x "),
  "\n",
  "gene-name count:", length(gene_counts[["gene_name"]]), "\n"
)

stopifnot(
  nrow(count_matrix) == nrow(gene_counts),
  length(gene_counts[["gene_name"]]) == nrow(count_matrix),
  ncol(count_matrix) == nrow(mx_meta)
)

rownames(count_matrix) <- as.character(
  gene_counts[["gene_name"]]
)

colnames(count_matrix) <- mx_meta$sample

storage.mode(count_matrix) <- "integer"

# ------------------------------------------------------------
# DESeq2
# ------------------------------------------------------------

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
  contrast = c(
    "condition",
    "IK1",
    "CON"
  )
)

res_dt <- as.data.table(
  as.data.frame(res),
  keep.rownames = "Gene"
)

setorder(res_dt, padj, na.last = TRUE)

res_dt[
  ,
  regulation := fifelse(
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
  )
]

sig <- res_dt[
  !is.na(padj) &
  padj < 0.05 &
  abs(log2FoldChange) > 1
]

# ------------------------------------------------------------
# Outputs
# ------------------------------------------------------------

fwrite(
  res_dt,
  file.path(
    out_dir,
    "Figure4_MXP5_DESeq2_results.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  sig,
  file.path(
    source_dir,
    "Figure4_MXP5_DEGs.tsv"
  ),
  sep = "\t"
)

norm <- as.data.table(
  counts(dds, normalized = TRUE),
  keep.rownames = "Gene"
)

fwrite(
  norm,
  file.path(
    out_dir,
    "Figure4_MXP5_normalized_counts.tsv.gz"
  ),
  sep = "\t"
)

cat(
  "MXP5 genes tested:", nrow(res_dt), "\n",
  "Significant DEGs:", nrow(sig), "\n",
  "Up:", sum(sig$log2FoldChange > 0), "\n",
  "Down:", sum(sig$log2FoldChange < 0), "\n"
)
