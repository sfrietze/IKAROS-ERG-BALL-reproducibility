#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
})

source_dir <- "output/figure7/source_data"
geneset_file <- "data/gsea/sel_gene_sets.rds"

dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

files <- c(
  IK1 = file.path(
    source_dir,
    "Figure7_ERG_rescue_DESeq2_DOX_vs_control.tsv.gz"
  ),
  ERG_rescue_low = file.path(
    source_dir,
    "Figure7_ERG_rescue_DESeq2_DOX_OHT_low_vs_DOX.tsv.gz"
  ),
  ERG_rescue_high = file.path(
    source_dir,
    "Figure7_ERG_rescue_DESeq2_DOX_OHT_high_vs_DOX.tsv.gz"
  )
)

stopifnot(all(file.exists(files)))

gene_sets <- as.data.table(readRDS(geneset_file))

stopifnot(
  all(c("gene_symbol", "gs_name") %in% names(gene_sets))
)

gene_sets <- gene_sets[
  !is.na(gene_symbol) &
    gene_symbol != "" &
    !is.na(gs_name) &
    gs_name != ""
]

pathways <- split(
  gene_sets$gene_symbol,
  gene_sets$gs_name
)

pathways <- lapply(pathways, unique)

make_rank <- function(f) {
  x <- fread(f)

  x <- x[
    !is.na(gene_name) &
      gene_name != "" &
      is.finite(stat)
  ]

  x[, abs_stat := abs(stat)]

  setorder(
    x,
    gene_name,
    -abs_stat
  )

  x <- x[!duplicated(gene_name)]

  r <- x$stat
  names(r) <- x$gene_name

  sort(r, decreasing = TRUE)
}

run_gsea <- function(name, f) {
  ranks <- make_rank(f)

  fg <- fgseaMultilevel(
    pathways = pathways,
    stats = ranks,
    minSize = 15,
    maxSize = 500,
    eps = 0
  )

  fg <- as.data.table(fg)

  fg[, analysis := name]

  fg[
    ,
    direction := fifelse(
      NES > 0,
      "Up",
      "Down"
    )
  ]

  setcolorder(
    fg,
    c(
      "analysis",
      "pathway",
      "NES",
      "pval",
      "padj",
      "size",
      "direction",
      "leadingEdge"
    )
  )

  fg[, abs_NES := abs(NES)]

  setorder(
    fg,
    padj,
    -abs_NES
  )

  fg[, abs_NES := NULL]

  fg
}

gsea <- rbindlist(
  Map(
    run_gsea,
    names(files),
    files
  ),
  fill = TRUE
)

gsea_export <- copy(gsea)

gsea_export[
  ,
  leadingEdge := vapply(
    leadingEdge,
    paste,
    collapse = ";",
    FUN.VALUE = character(1)
  )
]

fwrite(
  gsea_export,
  file.path(
    source_dir,
    "Figure7_ERG_rescue_GSEA_all_contrasts.tsv.gz"
  ),
  sep = "\t"
)

for (a in names(files)) {
  fwrite(
    gsea_export[analysis == a],
    file.path(
      source_dir,
      paste0(
        "Figure7_ERG_rescue_GSEA_",
        a,
        ".tsv.gz"
      )
    ),
    sep = "\t"
  )
}

cat("\n===== RESCUE GSEA =====\n")

print(
  gsea_export[
    padj < 0.05,
    .(
      analysis,
      pathway,
      NES,
      padj,
      size
    )
  ][order(analysis, padj)][
    ,
    head(.SD, 15),
    by = analysis
  ]
)
