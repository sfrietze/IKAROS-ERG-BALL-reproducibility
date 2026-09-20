suppressPackageStartupMessages({
  library(data.table)
})

domain_file <- "output/figure7/source_data/Figure7G_differential_regions_ranked.tsv"
rna_file <- "data/figure7/Figure7C_MXP5_DESeq2_results.csv"

if (!file.exists(domain_file)) {
  stop("Missing domain file: ", domain_file)
}

if (!file.exists(rna_file)) {
  stop("Missing RNA file: ", rna_file)
}

domains <- fread(domain_file)

rna <- fread(rna_file)

gene_col <- intersect(c("Gene", "gene", "gene_name", "symbol"), names(rna))
if (!length(gene_col)) {
  stop("Could not identify RNA gene column")
}
setnames(rna, gene_col[1], "gene")

required_rna <- c("gene", "log2FoldChange", "padj")
missing_rna <- setdiff(required_rna, names(rna))
if (length(missing_rna)) {
  stop("Missing RNA columns: ", paste(missing_rna, collapse = ", "))
}

deg_map <- domains[
  !is.na(DEG_genes_inside) & DEG_genes_inside != "",
  .(
    gene = trimws(unlist(strsplit(DEG_genes_inside, ",")))
  ),
  by = .(
    rank,
    domain_id,
    chr,
    domain_start,
    domain_end,
    n_loops,
    n_loss,
    n_gain,
    direction_class,
    min_FDR,
    median_logFC
  )
]

deg_map <- merge(
  deg_map,
  rna[, .(gene, RNA_log2FC = log2FoldChange, RNA_padj = padj)],
  by = "gene",
  all.x = TRUE
)

deg_map[, concordant := fifelse(
  is.na(RNA_log2FC) |
    !direction_class %in% c("Loss", "Gain"),
  NA,
  (direction_class == "Loss" & RNA_log2FC < 0) |
    (direction_class == "Gain" & RNA_log2FC > 0)
)]

cat("\n=== TOP LOSS DOMAIN DEGs ===\n")
print(
  deg_map[
    direction_class == "Loss"
  ][
    order(rank, RNA_padj)
  ][
    1:min(.N, 30)
  ]
)

cat("\n=== TOP GAIN DOMAIN DEGs ===\n")
print(
  deg_map[
    direction_class == "Gain"
  ][
    order(rank, RNA_padj)
  ][
    1:min(.N, 30)
  ]
)

cat("\n=== CONCORDANCE ===\n")
print(
  deg_map[
    direction_class %in% c("Loss", "Gain") &
      !is.na(RNA_log2FC),
    .(
      N = .N,
      concordant = sum(concordant),
      discordant = sum(!concordant),
      fraction_concordant = mean(concordant)
    ),
    by = direction_class
  ]
)

dir.create(
  "output/figure7/source_data",
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  deg_map,
  "output/figure7/source_data/Figure7_differential_domain_DEG_annotations.tsv",
  sep = "\t"
)
