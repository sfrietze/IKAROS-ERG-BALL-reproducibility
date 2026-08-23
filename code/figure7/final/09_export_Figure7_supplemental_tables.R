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

# ERG CRISPRi differential expression
copy_table(
  "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz",
  "Table_S11_ERG_CRISPRi_DEGs.tsv.gz"
)

# ERG CRISPRi pathway analysis
copy_table(
  "output/figure7/source_data/Figure7_ERG_CRISPRi_GSEA_primary.tsv.gz",
  "Table_S11_ERG_CRISPRi_pathways.tsv.gz"
)

# ERG-ERT2 rescue differential expression
copy_table(
  "output/figure7/source_data/Figure7_ERG_rescue_DESeq2_all_contrasts.tsv.gz",
  "Table_S12_ERG_rescue_DEGs.tsv.gz"
)

cat(
  "
Figure 7 supplemental tables exported successfully.
"
)
