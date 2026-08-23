#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

source_dir <- "output/figure7/source_data"

integration_file <- file.path(
  source_dir,
  "Figure7_ERG_CRISPRi_ChIP_gene_integration.tsv.gz"
)

peak_gene_file <- file.path(
  source_dir,
  "Figure7_ERG_CRISPRi_ERG_ChIP_peak_to_gene.tsv.gz"
)

geneset_file <- "data/gsea/sel_gene_sets.rds"

stopifnot(
  file.exists(integration_file),
  file.exists(peak_gene_file),
  file.exists(geneset_file)
)

x <- fread(integration_file)
peak_gene <- fread(peak_gene_file)
gene_sets <- as.data.table(readRDS(geneset_file))

stopifnot(
  all(c(
    "gene_id",
    "gene_name",
    "log2FoldChange",
    "pvalue",
    "padj",
    "significant",
    "ERG_bound",
    "n_ERG_peaks",
    "n_shared",
    "n_CON_specific",
    "n_IK1_specific",
    "min_distance_to_TSS",
    "chip_class",
    "DEG_class"
  ) %in% names(x))
)

stopifnot(
  all(c("gene_symbol", "gs_name") %in% names(gene_sets))
)

cat("===== INPUT =====\n")
cat("Integration rows:", nrow(x), "\n")
cat("Integration genes:", uniqueN(x$gene_id), "\n")
cat("Peak-to-gene rows:", nrow(peak_gene), "\n")
cat("Gene-set rows:", nrow(gene_sets), "\n")
cat("Gene sets:", uniqueN(gene_sets$gs_name), "\n")

deg <- x[
  significant == TRUE
]

deg[
  ,
  direction := fifelse(
    log2FoldChange > 0,
    "Up",
    "Down"
  )
]

cat("\n===== PRIMARY ERG CRISPRI DEGS =====\n")
print(
  deg[
    ,
    .N,
    by = direction
  ][order(direction)]
)

cat("Total:", nrow(deg), "\n")

direct <- deg[
  ERG_bound == TRUE
]

cat("\n===== ERG-BOUND DEGS =====\n")
cat("ERG-bound DEGs:", nrow(direct), "\n")
cat(
  "Percent of all DEGs:",
  round(100 * nrow(direct) / nrow(deg), 2),
  "%\n"
)

print(
  direct[
    ,
    .N,
    by = .(direction, chip_class)
  ][order(direction, chip_class)]
)

chip_summary <- deg[
  ,
  .(
    total_DEGs = .N,
    ERG_bound = sum(ERG_bound, na.rm = TRUE),
    shared = sum(ERG_shared, na.rm = TRUE),
    CON_specific = sum(ERG_CON_specific, na.rm = TRUE),
    IK1_specific = sum(ERG_IK1_specific, na.rm = TRUE)
  ),
  by = direction
]

for (j in c(
  "ERG_bound",
  "shared",
  "CON_specific",
  "IK1_specific"
)) {
  chip_summary[
    ,
    paste0(j, "_percent") :=
      100 * get(j) / total_DEGs
  ]
}

setcolorder(
  chip_summary,
  c(
    "direction",
    "total_DEGs",
    "ERG_bound",
    "ERG_bound_percent",
    "shared",
    "shared_percent",
    "CON_specific",
    "CON_specific_percent",
    "IK1_specific",
    "IK1_specific_percent"
  )
)

fwrite(
  chip_summary,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_direct_target_summary.tsv"
  ),
  sep = "\t"
)

direct_out <- direct[
  order(
    direction,
    padj,
    -abs(log2FoldChange)
  ),
  .(
    gene_id,
    gene_name,
    gene_biotype,
    baseMean,
    log2FoldChange,
    lfcSE,
    stat,
    pvalue,
    padj,
    direction,
    ERG_bound,
    n_ERG_peaks,
    n_shared,
    n_CON_specific,
    n_IK1_specific,
    min_distance_to_TSS,
    chip_class
  )
]

fwrite(
  direct_out,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ERG_bound_DEGs.tsv"
  ),
  sep = "\t"
)

con_specific <- direct[
  ERG_CON_specific == TRUE
][
  order(
    padj,
    -abs(log2FoldChange)
  ),
  .(
    gene_id,
    gene_name,
    gene_biotype,
    baseMean,
    log2FoldChange,
    pvalue,
    padj,
    direction,
    n_ERG_peaks,
    n_shared,
    n_CON_specific,
    n_IK1_specific,
    min_distance_to_TSS,
    chip_class
  )
]

fwrite(
  con_specific,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_CON_specific_ERG_bound_DEGs.tsv"
  ),
  sep = "\t"
)

shared <- direct[
  ERG_shared == TRUE
][
  order(
    padj,
    -abs(log2FoldChange)
  ),
  .(
    gene_id,
    gene_name,
    gene_biotype,
    baseMean,
    log2FoldChange,
    pvalue,
    padj,
    direction,
    n_ERG_peaks,
    n_shared,
    n_CON_specific,
    n_IK1_specific,
    min_distance_to_TSS,
    chip_class
  )
]

fwrite(
  shared,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_shared_ERG_bound_DEGs.tsv"
  ),
  sep = "\t"
)

gs <- unique(
  gene_sets[
    !is.na(gene_symbol) &
      gene_symbol != "" &
      !is.na(gs_name) &
      gs_name != "",
    .(
      gene_name = gene_symbol,
      pathway = gs_name
    )
  ]
)

direct_pathways <- merge(
  direct_out[
    ,
    .(
      gene_id,
      gene_name,
      log2FoldChange,
      padj,
      direction,
      chip_class,
      n_shared,
      n_CON_specific,
      n_IK1_specific
    )
  ],
  gs,
  by = "gene_name",
  allow.cartesian = TRUE
)

setorder(
  direct_pathways,
  pathway,
  direction,
  padj
)

fwrite(
  direct_pathways,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ERG_bound_DEG_pathway_membership.tsv.gz"
  ),
  sep = "\t"
)

pathway_summary <- direct_pathways[
  ,
  .(
    n_direct_DEGs = uniqueN(gene_id),
    n_up = uniqueN(gene_id[direction == "Up"]),
    n_down = uniqueN(gene_id[direction == "Down"]),
    n_CON_specific = uniqueN(
      gene_id[n_CON_specific > 0]
    ),
    n_shared = uniqueN(
      gene_id[n_shared > 0]
    )
  ),
  by = pathway
]

setorder(
  pathway_summary,
  -n_direct_DEGs,
  pathway
)

fwrite(
  pathway_summary,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ERG_bound_DEG_pathway_membership_summary.tsv"
  ),
  sep = "\t"
)

cat("\n===== DIRECT-TARGET SUMMARY =====\n")
print(chip_summary)

cat("\n===== CON-SPECIFIC ERG-BOUND DEGS =====\n")
cat("N:", nrow(con_specific), "\n")
print(
  con_specific[
    1:min(.N, 30),
    .(
      gene_name,
      log2FoldChange,
      padj,
      direction,
      n_CON_specific,
      min_distance_to_TSS
    )
  ]
)

cat("\n===== SHARED ERG-BOUND DEGS =====\n")
cat("N:", nrow(shared), "\n")
print(
  shared[
    1:min(.N, 30),
    .(
      gene_name,
      log2FoldChange,
      padj,
      direction,
      n_shared,
      min_distance_to_TSS
    )
  ]
)

cat("\n===== PATHWAY DATABASE =====\n")
cat("File:", normalizePath(geneset_file), "\n")
cat("Gene sets:", uniqueN(gene_sets$gs_name), "\n")
cat("Unique genes:", uniqueN(gene_sets$gene_symbol), "\n")

cat("\n===== MOST REPRESENTED PATHWAYS AMONG ERG-BOUND DEGS =====\n")
print(head(pathway_summary, 30))

cat("\nDirect-target analysis complete.\n")
