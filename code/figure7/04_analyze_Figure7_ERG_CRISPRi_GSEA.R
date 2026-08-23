#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
  library(ggplot2)
})

source_dir <- "output/figure7/source_data"
figure_dir <- "output/figure7/figures"
geneset_file <- "data/gsea/sel_gene_sets.rds"

dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

files <- c(
  primary = file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
  ),
  ERG_g1 = file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_ERG_g1.tsv.gz"
  ),
  ERG_g2 = file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_ERG_g2.tsv.gz"
  )
)

gene_sets <- as.data.table(
  readRDS(geneset_file)
)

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

pathways <- lapply(
  pathways,
  unique
)

make_rank <- function(f) {

  x <- fread(f)

  x <- x[
    !is.na(gene_name) &
      gene_name != "" &
      is.finite(stat)
  ]

  # One entry per gene symbol.
  x[, abs_stat := abs(stat)]

  setorder(
    x,
    gene_name,
    -abs_stat
  )

  x <- x[
    !duplicated(gene_name)
  ]

  r <- x$stat
  names(r) <- x$gene_name

  sort(
    r,
    decreasing = TRUE
  )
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

  fg[
    ,
    analysis := name
  ]

  fg[
    ,
    direction := fifelse(
      NES > 0,
      "Up in ERG CRISPRi",
      "Down in ERG CRISPRi"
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

## leadingEdge is a list-column; convert for TSV export.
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
    "Figure7_ERG_CRISPRi_GSEA_all_contrasts.tsv.gz"
  ),
  sep = "\t"
)

for (a in names(files)) {

  fwrite(
    gsea_export[
      analysis == a
    ],
    file.path(
      source_dir,
      paste0(
        "Figure7_ERG_CRISPRi_GSEA_",
        a,
        ".tsv.gz"
      )
    ),
    sep = "\t"
  )
}

## ------------------------------------------------------------
## Pathway concordance between the two ERG guides
## ------------------------------------------------------------

g1 <- gsea[
  analysis == "ERG_g1",
  .(
    pathway,
    g1_NES = NES,
    g1_padj = padj
  )
]

g2 <- gsea[
  analysis == "ERG_g2",
  .(
    pathway,
    g2_NES = NES,
    g2_padj = padj
  )
]

guide_pathways <- merge(
  g1,
  g2,
  by = "pathway",
  all = FALSE
)

guide_pathways[
  ,
  concordant_direction :=
    sign(g1_NES) == sign(g2_NES)
]

guide_pathways[
  ,
  significant_both :=
    g1_padj < 0.05 &
    g2_padj < 0.05
]

guide_pathways[
  ,
  max_guide_padj := pmax(
    g1_padj,
    g2_padj,
    na.rm = TRUE
  )
]

setorder(
  guide_pathways,
  -significant_both,
  max_guide_padj
)

guide_pathways[
  ,
  max_guide_padj := NULL
]

fwrite(
  guide_pathways,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_GSEA_guide_concordance.tsv"
  ),
  sep = "\t"
)

gsea_cor <- cor(
  guide_pathways$g1_NES,
  guide_pathways$g2_NES,
  use = "complete.obs",
  method = "pearson"
)

gsea_spearman <- cor(
  guide_pathways$g1_NES,
  guide_pathways$g2_NES,
  use = "complete.obs",
  method = "spearman"
)

gsea_stats <- data.table(
  metric = c(
    "Pearson_NES_r",
    "Spearman_NES_rho",
    "concordant_direction_percent",
    "significant_in_both_guides"
  ),
  value = c(
    gsea_cor,
    gsea_spearman,
    100 * mean(
      guide_pathways$concordant_direction,
      na.rm = TRUE
    ),
    sum(
      guide_pathways$significant_both,
      na.rm = TRUE
    )
  )
)

fwrite(
  gsea_stats,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_GSEA_guide_concordance_statistics.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Primary pathway summary plot
## ------------------------------------------------------------

primary <- gsea[
  analysis == "primary" &
    !is.na(padj) &
    padj < 0.05
]

up <- primary[
  NES > 0
][
  order(padj, -NES)
][
  1:min(.N, 10)
]

down <- primary[
  NES < 0
][
  order(padj, NES)
][
  1:min(.N, 10)
]

plot_dt <- rbind(
  up,
  down
)

plot_dt[
  ,
  pathway_label := gsub(
    "_",
    " ",
    pathway
  )
]

plot_dt[
  ,
  pathway_label := factor(
    pathway_label,
    levels = rev(
      pathway_label[
        order(NES)
      ]
    )
  )
]

p <- ggplot(
  plot_dt,
  aes(
    x = NES,
    y = pathway_label
  )
) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.4
  ) +
  geom_point(
    size = 2.7
  ) +
  labs(
    x = "Normalized enrichment score",
    y = NULL,
    title = "ERG CRISPRi GSEA"
  ) +
  theme_classic(
    base_size = 10
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_GSEA_primary.pdf"
  ),
  p,
  width = 7.0,
  height = 5.8,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_GSEA_primary.png"
  ),
  p,
  width = 7.0,
  height = 5.8,
  dpi = 300
)

cat("\n===== PRIMARY GSEA =====\n")

print(
  primary[
    order(padj)
  ][
    1:min(.N, 30),
    .(
      pathway,
      NES,
      padj
    )
  ]
)

cat("\n===== GUIDE PATHWAY CONCORDANCE =====\n")
print(gsea_stats)

cat(
  "\nSignificant primary pathways:",
  nrow(primary),
  "\n"
)

cat(
  "Significant in both guides:",
  sum(
    guide_pathways$significant_both,
    na.rm = TRUE
  ),
  "\n"
)
