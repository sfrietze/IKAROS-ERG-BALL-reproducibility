suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(rtracklayer)
})

counts_file <- "data/rna/raw_counts.tsv"
meta_file <- "data/rna/sample_metadata.tsv"
gtf_file <- "/slipstream_old/home/sethandy/reference/gencode.v36.annotation.gtf"
out_file <- "data/rna/induction_normalized_counts.tsv.gz"

counts <- fread(counts_file)
meta <- fread(meta_file)

sample_cols <- meta$sample

stopifnot(all(sample_cols %in% names(counts)))

count_mat <- as.matrix(counts[, ..sample_cols])
rownames(count_mat) <- counts$GeneID

dds <- DESeqDataSetFromMatrix(
  countData = round(count_mat),
  colData = as.data.frame(meta),
  design = ~ 1
)

dds <- estimateSizeFactors(dds)

norm <- counts(dds, normalized = TRUE)

gtf <- import(gtf_file)

genes <- unique(
  as.data.table(mcols(gtf))[
    !is.na(gene_id) & !is.na(gene_name),
    .(gene_id, gene_name)
  ]
)

genes[, gene_id := sub("\\..*$", "", gene_id)]

dt <- as.data.table(norm, keep.rownames = "GeneID")
dt[, gene_id_base := sub("\\..*$", "", GeneID)]

dt <- merge(
  dt,
  genes,
  by.x = "gene_id_base",
  by.y = "gene_id",
  all.x = TRUE,
  sort = FALSE
)

setnames(dt, "gene_name", "Gene")

setcolorder(
  dt,
  c("GeneID", "Gene", sample_cols)
)

fwrite(
  dt[, c("GeneID", "Gene", sample_cols), with = FALSE],
  out_file,
  sep = "\t"
)

print(
  dt[Gene == "ERG",
     c("GeneID", "Gene", sample_cols),
     with = FALSE]
)

message("Wrote: ", out_file)
