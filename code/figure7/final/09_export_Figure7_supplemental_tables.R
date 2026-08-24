#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

outdir <- "output/supplemental_tables"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

copy_table <- function(infile, outfile) {
  stopifnot(file.exists(infile))
  x <- fread(infile)
  fwrite(
    x,
    file.path(outdir, outfile),
    sep = "\t",
    compress = if (grepl("\\.gz$", outfile)) "gzip" else "none"
  )
  cat("Wrote:", file.path(outdir, outfile), "\n")
}

# S Table 11A: ERG CRISPRi differential expression
copy_table(
  "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz",
  "Table_S11A_ERG_CRISPRi_DEGs.tsv.gz"
)

# S Table 11B: ERG CRISPRi GSEA
copy_table(
  "output/figure7/source_data/Figure7_ERG_CRISPRi_GSEA_primary.tsv.gz",
  "Table_S11B_ERG_CRISPRi_pathways.tsv.gz"
)

# S Table 11C: ERG-ERT2 differential expression
copy_table(
  "output/figure7/source_data/Figure7_ERG_rescue_DESeq2_all_contrasts.tsv.gz",
  "Table_S11C_ERG_ERT2_DEGs.tsv.gz"
)

# S Table 11D: IK1 / ERG CRISPRi / ERG-ERT2 gene classification
class_file <- "output/figure7/final/source_data/Figure7_IK1_ERG_gene_classification.tsv.gz"

if (!file.exists(class_file)) {
  status <- system2(
    "Rscript",
    "code/figure7/final/03c_classify_Figure7_IK1_ERG_gene_classes.R"
  )
  if (status != 0L || !file.exists(class_file)) {
    stop("Failed to generate IK1/ERG gene classification table.")
  }
}

d <- fread(class_file)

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

stopifnot(all(keep %in% names(d)))

fwrite(
  d[, ..keep],
  file.path(
    outdir,
    "Table_S11D_IK1_ERG_gene_classification.tsv.gz"
  ),
  sep = "\t",
  compress = "gzip"
)

cat(
  "Wrote:",
  file.path(
    outdir,
    "Table_S11D_IK1_ERG_gene_classification.tsv.gz"
  ),
  "\n"
)

# S Table 11E: IK1 / ERG-ERT2 pathway reversal
copy_table(
  "output/figure7/source_data/Figure7_ERG_rescue_GSEA_pathway_reversal.tsv.gz",
  "Table_S11E_IK1_ERG_ERT2_pathways.tsv.gz"
)

cat("\nS Table 11 exports completed successfully.\n")
