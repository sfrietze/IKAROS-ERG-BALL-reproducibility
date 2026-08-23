suppressPackageStartupMessages({
  library(data.table)
})

genes_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_38_shared_rescued_genes.tsv"
)

peca_con <- paste0(
  "data/PECA/induction/differential/PDX2/",
  "PDX2_CON_specific_network.txt"
)

peca_ik1 <- paste0(
  "data/PECA/induction/differential/PDX2/",
  "PDX2_IK1_specific_network.txt"
)

outdir <- "output/figure7/final/source_data"

stopifnot(file.exists(genes_file))
stopifnot(file.exists(peca_con))

genes <- fread(genes_file)

stopifnot(nrow(genes) == 38)
stopifnot("gene_name" %in% names(genes))

genes[, gene_name := as.character(gene_name)]

## ------------------------------------------------------------
## Read PECA differential networks
## ------------------------------------------------------------

con <- fread(peca_con)

cat("\n===== PDX2 CON PECA COLUMNS =====\n")
print(names(con))

stopifnot(all(c("TF", "TG") %in% names(con)))

con[, `:=`(
  TF = as.character(TF),
  TG = as.character(TG)
)]

erg_con <- con[TF == "ERG"]

cat("\n===== ALL CON-SPECIFIC ERG EDGES =====\n")
cat("ERG edges:", nrow(erg_con), "\n")

if ("Score" %in% names(erg_con)) {
  setorder(erg_con, -Score)
}

print(head(erg_con, 30))

## ------------------------------------------------------------
## Determine whether an IK1-specific counterpart exists
## ------------------------------------------------------------

if (file.exists(peca_ik1)) {

  ik1 <- fread(peca_ik1)

  stopifnot(all(c("TF", "TG") %in% names(ik1)))

  ik1[, `:=`(
    TF = as.character(TF),
    TG = as.character(TG)
  )]

  erg_ik1 <- ik1[TF == "ERG"]

} else {

  warning(
    "No PDX2_IK1_specific_network.txt found; ",
    "IK1-specific ERG edges will not be evaluated."
  )

  erg_ik1 <- data.table(TF = character(), TG = character())
}

cat("\n===== IK1-SPECIFIC ERG EDGES =====\n")
cat("ERG edges:", nrow(erg_ik1), "\n")

if (nrow(erg_ik1)) {
  if ("Score" %in% names(erg_ik1)) {
    setorder(erg_ik1, -Score)
  }
  print(head(erg_ik1, 30))
}

## ------------------------------------------------------------
## Intersect PECA ERG targets with the fixed 38-gene set
## ------------------------------------------------------------

genes[, PECA_ERG_CON_specific := gene_name %chin% erg_con$TG]
genes[, PECA_ERG_IK1_specific := gene_name %chin% erg_ik1$TG]

genes[, PECA_ERG_support := fifelse(
  PECA_ERG_CON_specific & !PECA_ERG_IK1_specific,
  "CON-specific ERG target",
  fifelse(
    PECA_ERG_CON_specific & PECA_ERG_IK1_specific,
    "ERG target in both differential sets",
    fifelse(
      !PECA_ERG_CON_specific & PECA_ERG_IK1_specific,
      "IK1-specific ERG target",
      "No differential PECA ERG edge"
    )
  )
)]

## Attach CON PECA statistics where available
con_cols <- intersect(
  c("TG", "corr", "Fold", "Activity", "Score"),
  names(erg_con)
)

con_annot <- unique(
  erg_con[, ..con_cols],
  by = "TG"
)

setnames(
  con_annot,
  setdiff(names(con_annot), "TG"),
  paste0("PECA_CON_", setdiff(names(con_annot), "TG"))
)

genes <- merge(
  genes,
  con_annot,
  by.x = "gene_name",
  by.y = "TG",
  all.x = TRUE,
  sort = FALSE
)

## ------------------------------------------------------------
## Summary
## ------------------------------------------------------------

cat("\n============================================\n")
cat(" 38 RESCUED SHARED GENES x PECA ERG\n")
cat("============================================\n\n")

summary <- genes[, .(
  N = .N,
  PECA_CON_ERG_N = sum(PECA_ERG_CON_specific),
  PECA_IK1_ERG_N = sum(PECA_ERG_IK1_specific)
), by = class]

summary[, PECA_CON_ERG_percent :=
          100 * PECA_CON_ERG_N / N]

print(summary)

cat("\n===== OVERALL =====\n")

overall <- genes[, .(
  N = .N,
  PECA_CON_ERG_N = sum(PECA_ERG_CON_specific),
  PECA_CON_ERG_percent =
    100 * mean(PECA_ERG_CON_specific),
  PECA_IK1_ERG_N = sum(PECA_ERG_IK1_specific)
)]

print(overall)

cat("\n===== PECA-SUPPORTED 38 GENES =====\n")

show_cols <- intersect(
  c(
    "gene_name",
    "class",
    "IK1_log2FC",
    "ERG_CRISPRi_log2FC",
    "ERG_rescue_high_log2FC",
    "PECA_ERG_support",
    "PECA_CON_corr",
    "PECA_CON_Fold",
    "PECA_CON_Activity",
    "PECA_CON_Score"
  ),
  names(genes)
)

print(
  genes[
    PECA_ERG_CON_specific == TRUE,
    ..show_cols
  ][order(-PECA_CON_Score)]
)

cat("\n===== ITGA6 =====\n")

print(
  genes[gene_name == "ITGA6", ..show_cols]
)

## ------------------------------------------------------------
## Write
## ------------------------------------------------------------

fwrite(
  genes,
  file.path(
    outdir,
    "Figure7_38_shared_rescued_genes_PECA_ERG.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary,
  file.path(
    outdir,
    "Figure7_38_shared_rescued_genes_PECA_ERG_summary.tsv"
  ),
  sep = "\t"
)

cat("\nDone.\n")
