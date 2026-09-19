#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
  library(ggplot2)
  library(openxlsx)
})

rna_file <- "data/rna/deseq2_results.tsv.gz"
geneset_file <- "data/gsea/sel_gene_sets.rds"

output_dir <- "output/figure1"
figure_dir <- file.path(output_dir, "figures")
source_dir <- file.path(output_dir, "source_data")
table_dir <- "output/supplemental_tables"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

rna <- fread(rna_file)

required <- c("Gene", "stat")
missing <- setdiff(required, names(rna))

if (length(missing)) {
  stop("Missing RNA columns: ", paste(missing, collapse = ", "))
}

ranked <- rna[
  !is.na(Gene) &
  Gene != "" &
  is.finite(stat),
  .(Gene, stat)
]

ranked <- ranked[
  order(Gene, -abs(stat))
][
  !duplicated(Gene)
]

ranked_genes <- ranked$stat
names(ranked_genes) <- ranked$Gene
ranked_genes <- sort(ranked_genes, decreasing = TRUE)

gene_sets <- readRDS(geneset_file)

required_sets <- c("gene_symbol", "gs_name")
missing_sets <- setdiff(required_sets, names(gene_sets))

if (length(missing_sets)) {
  stop(
    "Missing gene-set columns: ",
    paste(missing_sets, collapse = ", ")
  )
}

gene_sets <- as.data.table(gene_sets)[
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

set.seed(1)

gsea <- fgsea(
  pathways = pathways,
  stats = ranked_genes,
  maxSize = 1000
)

gsea <- as.data.table(gsea)
gsea[, abs_NES__ := abs(NES)]
setorder(gsea, padj, -abs_NES__)
gsea[, abs_NES__ := NULL]

gsea_export <- copy(gsea)
gsea_export[, leadingEdge := vapply(
  leadingEdge,
  paste,
  collapse = ";",
  FUN.VALUE = character(1)
)]

fwrite(
  gsea_export,
  file.path(output_dir, "GSEA_results_all.tsv"),
  sep = "\t"
)

fwrite(
  gsea_export,
  file.path(table_dir, "Table_S3_GSEA.tsv"),
  sep = "\t"
)

write.xlsx(
  list(`GSEA results` = as.data.frame(gsea_export)),
  file = file.path(table_dir, "Table_S3_GSEA.xlsx"),
  overwrite = TRUE,
  asTable = TRUE,
  freezePane = TRUE,
  autoFilter = TRUE
)

ranking_out <- data.table(
  rank = seq_along(ranked_genes),
  Gene = names(ranked_genes),
  stat = as.numeric(ranked_genes)
)

fwrite(
  ranking_out,
  file.path(
    source_dir,
    "RNA_DESeq2_GSEA_ranking.tsv.gz"
  ),
  sep = "\t"
)

selected_ids <- c(
  "REACTOME_ANTIGEN_ACTIVATES_B_CELL_RECEPTOR_BCR_LEADING_TO_GENERATION_OF_SECOND_MESSENGERS",
  "REACTOME_ELEVATION_OF_CYTOSOLIC_CA2_LEVELS",
  "BIOCARTA_CARM1_PATHWAY",
  "REACTOME_TNF_SIGNALING",
  "REACTOME_CD22_MEDIATED_BCR_REGULATION",
  "REACTOME_INTERFERON_GAMMA_SIGNALING",
  "REACTOME_INTERLEUKIN_21_SIGNALING",
  "REACTOME_INTERLEUKIN_2_SIGNALING",
  "REACTOME_S_PHASE",
  "HALLMARK_MTORC1_SIGNALING",
  "KEGG_SPLICEOSOME",
  "WP_DNA_REPLICATION",
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_MYC_TARGETS_V2",
  "REACTOME_TRANSLATION",
  "HALLMARK_MYC_TARGETS_V1"
)

labels <- c(
  REACTOME_ANTIGEN_ACTIVATES_B_CELL_RECEPTOR_BCR_LEADING_TO_GENERATION_OF_SECOND_MESSENGERS =
    "Antigen activates BCR",
  REACTOME_ELEVATION_OF_CYTOSOLIC_CA2_LEVELS =
    "Elevation of cytosolic Ca2+",
  BIOCARTA_CARM1_PATHWAY =
    "CARM1 pathway",
  REACTOME_TNF_SIGNALING =
    "TNF signaling",
  REACTOME_CD22_MEDIATED_BCR_REGULATION =
    "CD22-mediated BCR signaling",
  REACTOME_INTERFERON_GAMMA_SIGNALING =
    "Interferon gamma signaling",
  REACTOME_INTERLEUKIN_21_SIGNALING =
    "Interleukin 21 signaling",
  REACTOME_INTERLEUKIN_2_SIGNALING =
    "Interleukin 2 signaling",
  REACTOME_S_PHASE =
    "S phase",
  HALLMARK_MTORC1_SIGNALING =
    "mTORC1 signaling",
  KEGG_SPLICEOSOME =
    "Spliceosome",
  WP_DNA_REPLICATION =
    "DNA replication",
  HALLMARK_E2F_TARGETS =
    "E2F targets",
  HALLMARK_MYC_TARGETS_V2 =
    "MYC targets V2",
  REACTOME_TRANSLATION =
    "Translation",
  HALLMARK_MYC_TARGETS_V1 =
    "MYC targets V1"
)

selected <- gsea[
  pathway %in% selected_ids
]

selected[, pathway_label := labels[pathway]]
selected[, Direction := fifelse(
  NES > 0,
  "Activated",
  "Inhibited"
)]

selected[, pathway_label := factor(
  pathway_label,
  levels = rev(labels[selected_ids])
)]

setorder(selected, pathway_label)

selected_export <- copy(selected)
selected_export[, leadingEdge := vapply(
  leadingEdge,
  paste,
  collapse = ";",
  FUN.VALUE = character(1)
)]

fwrite(
  selected_export,
  file.path(
    source_dir,
    "Figure1C_GSEA_selected.tsv"
  ),
  sep = "\t"
)

colors <- c(
  Activated = "#BC412B",
  Inhibited = "#577AB2"
)

p <- ggplot(
  selected,
  aes(
    x = NES,
    y = pathway_label,
    fill = Direction
  )
) +
  geom_col(width = 0.75) +
  scale_fill_manual(
    values = colors,
    breaks = c("Inhibited", "Activated")
  ) +
  labs(
    x = "NES",
    y = NULL,
    title = "GSEA",
    fill = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),
    axis.line = element_blank(),
    axis.text = element_text(
      colour = "black"
    ),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.6
    ),
    plot.title = element_text(
      size = 13,
      face = "plain",
      hjust = 0.5
    ),
    legend.position = "none",
    plot.margin = margin(6, 6, 6, 6)
  )

ggsave(
  file.path(figure_dir, "Figure1C_GSEA.pdf"),
  p,
  width = 3.5,
  height = 5.6,
  device = cairo_pdf
)

ggsave(
  file.path(figure_dir, "Figure1C_GSEA.png"),
  p,
  width = 3.5,
  height = 5.6,
  dpi = 600
)

cat("Ranked genes:", length(ranked_genes), "\n")
cat("Gene sets:", length(pathways), "\n")
cat("GSEA results:", nrow(gsea), "\n")
cat("Selected pathways:", nrow(selected), "\n")
cat(
  "Activated:",
  selected[Direction == "Activated", .N],
  "\n"
)
cat(
  "Inhibited:",
  selected[Direction == "Inhibited", .N],
  "\n"
)
