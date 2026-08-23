#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

counts_file <- "data/rna/raw_counts.tsv"
metadata_file <- "data/rna/sample_metadata.tsv"

gene_coord_file <-
  "output/figure3/derived/gencode.v36_gene_coordinates.tsv"

out_dir <- "output/figure7/derived"
source_dir <- "output/figure7/source_data"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

## ------------------------------------------------------------
## Load canonical inputs
## ------------------------------------------------------------

counts <- fread(counts_file)
meta <- fread(metadata_file)
genes <- fread(gene_coord_file)

stopifnot(
  "GeneID" %in% names(counts),
  all(
    c(
      "sample",
      "cell_line",
      "condition"
    ) %in% names(meta)
  ),
  all(
    c(
      "gene_id",
      "gene_name"
    ) %in% names(genes)
  )
)

## ------------------------------------------------------------
## GENCODE v36 Ensembl -> gene symbol mapping
## Same logic used in Figure 3 MXP5-only analysis
## ------------------------------------------------------------

genes[
  ,
  ensembl_gene_id :=
    sub("\\..*$", "", gene_id)
]

gene_map <- unique(
  genes[
    !is.na(gene_name) &
      gene_name != "",
    .(
      ensembl_gene_id,
      gene_name
    )
  ],
  by = "ensembl_gene_id"
)

## ------------------------------------------------------------
## PDX2 samples only
## ------------------------------------------------------------

pdx_meta <- meta[
  cell_line == "PDX2"
]

pdx_meta[
  ,
  condition := factor(
    condition,
    levels = c(
      "CON",
      "IK1"
    )
  )
]

cat("\n===== PDX2 METADATA =====\n")
print(pdx_meta)

cat(
  "\nPDX2 samples:",
  nrow(pdx_meta),
  "\n"
)

cat(
  "Conditions:\n"
)

print(
  pdx_meta[
    ,
    .N,
    by = condition
  ]
)

stopifnot(
  nrow(pdx_meta) == 4L,
  all(
    pdx_meta$sample %in%
      names(counts)
  )
)

## ------------------------------------------------------------
## Map raw Ensembl counts to gene symbols
## ------------------------------------------------------------

counts[
  ,
  ensembl_gene_id :=
    sub("\\..*$", "", GeneID)
]

mapped <- merge(
  gene_map,
  counts,
  by = "ensembl_gene_id",
  all = FALSE
)

## Sum duplicated gene symbols,
## matching Figure 3 MXP5-only workflow.

gene_counts <- mapped[
  ,
  lapply(
    .SD,
    sum,
    na.rm = TRUE
  ),
  by = gene_name,
  .SDcols = pdx_meta$sample
]

samples <- pdx_meta$sample

count_matrix <- data.matrix(
  as.data.frame(
    gene_counts[
      ,
      ..samples
    ]
  )
)

rownames(count_matrix) <-
  as.character(
    gene_counts[["gene_name"]]
  )

colnames(count_matrix) <-
  pdx_meta$sample

storage.mode(count_matrix) <- "integer"

stopifnot(
  nrow(count_matrix) ==
    nrow(gene_counts),
  ncol(count_matrix) ==
    nrow(pdx_meta)
)

cat(
  "\nGene-count dimensions:",
  paste(
    dim(count_matrix),
    collapse = " x "
  ),
  "\n"
)

## ------------------------------------------------------------
## DESeq2
## PDX2 IK1 induction vs PDX2 control
## ------------------------------------------------------------

coldata <- data.frame(
  condition =
    pdx_meta$condition,
  row.names =
    pdx_meta$sample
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

setorder(
  res_dt,
  padj,
  na.last = TRUE
)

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

## ------------------------------------------------------------
## Outputs
## ------------------------------------------------------------

fwrite(
  res_dt,
  file.path(
    out_dir,
    "Figure7_PDX2_IK1_DESeq2_results.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  res_dt,
  file.path(
    source_dir,
    "Figure7_PDX2_IK1_vs_CON_DESeq2.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  sig,
  file.path(
    source_dir,
    "Figure7_PDX2_IK1_vs_CON_DEGs.tsv"
  ),
  sep = "\t"
)

norm <- as.data.table(
  counts(
    dds,
    normalized = TRUE
  ),
  keep.rownames = "Gene"
)

fwrite(
  norm,
  file.path(
    out_dir,
    "Figure7_PDX2_IK1_normalized_counts.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Selected genes
## ------------------------------------------------------------

selected_genes <- c(
  "ERG",
  "IKZF1",
  "ITGA6",
  "CD34",
  "IL7R",
  "IL6R",
  "NRP1",
  "CCND2",
  "INPP4B"
)

cat("\n===== SELECTED GENES =====\n")

print(
  res_dt[
    Gene %in% selected_genes,
    .(
      Gene,
      baseMean,
      log2FoldChange,
      pvalue,
      padj,
      regulation
    )
  ][
    order(
      match(
        Gene,
        selected_genes
      )
    )
  ]
)

cat("\n===== PDX2 IK1 DESEQ2 SUMMARY =====\n")

cat(
  "Genes tested:",
  nrow(res_dt),
  "\n"
)

cat(
  "Significant DEGs:",
  nrow(sig),
  "\n"
)

cat(
  "Up:",
  sum(
    sig$log2FoldChange > 0
  ),
  "\n"
)

cat(
  "Down:",
  sum(
    sig$log2FoldChange < 0
  ),
  "\n"
)

cat(
  "\nPDX2 IK1 induction DESeq2 complete.\n"
)
