suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

rna <- as.matrix(read.delim(
  "data/figure2/multiome/SFig2E_RNA_scaled.tsv",
  row.names=1, check.names=FALSE
))

atac <- as.matrix(read.delim(
  "data/figure2/multiome/SFig2E_ATAC_linked_scaled.tsv",
  row.names=1, check.names=FALSE
))

rna_cols  <- c("HSC","CLP","Pro B","Pre Bl","Pre Bs","Immature B")
atac_cols <- c("V1","V2","V3","V4","V5","V6")
labels <- c("HSC","CLP","ProB","PreBIL","PreBIIS","Imm. B")

common <- intersect(rownames(rna), rownames(atac))
rna  <- rna[common, rna_cols, drop=FALSE]
atac <- atac[common, atac_cols, drop=FALSE]

colnames(rna) <- labels
colnames(atac) <- labels

# Stage specificity:
# value in target stage minus mean of other five stages
specificity <- function(m, i) {
  others <- setdiff(seq_len(ncol(m)), i)
  m[,i] - rowMeans(m[,others,drop=FALSE])
}

selected <- character()
blocks <- list()

for (i in seq_along(labels)) {

  rna_spec  <- specificity(rna, i)
  atac_spec <- specificity(atac, i)

  # Require both modalities to favor this stage.
  # Product rewards genes strong in BOTH RNA and ATAC.
  joint <- pmax(rna_spec, 0) * pmax(atac_spec, 0)

  # Don't reuse genes between developmental blocks
  joint[selected] <- -Inf

  ord <- order(joint, decreasing=TRUE)
  ord <- ord[is.finite(joint[ord]) & joint[ord] > 0]

  g <- names(joint)[head(ord, 20)]

  blocks[[labels[i]]] <- g
  selected <- c(selected, g)

  cat("\n", labels[i], ":", length(g), "\n")
  cat(paste(g, collapse=", "), "\n")
}

cat("\nTotal:", length(selected), "\n")

rna_plot <- rna[selected,,drop=FALSE]
atac_plot <- atac[selected,,drop=FALSE]

write.table(
  data.frame(
    gene=selected,
    block=rep(labels, lengths(blocks))
  ),
  "output/supplemental_figure2/source_data/FigureS2E_stage_associated_genes.tsv",
  sep="\t", quote=FALSE, row.names=FALSE
)

orange_fun <- colorRamp2(
  c(0,0.5,1),
  c("#f7f3ef","#f9b77e","#ff8c1a")
)

blue_fun <- colorRamp2(
  c(0,0.5,1),
  c("#eef1f3","#9db9d3","#4682b4")
)

split <- factor(
  rep(labels, lengths(blocks)),
  levels=labels
)

h1 <- Heatmap(
  rna_plot,
  name="scRNAseq\navg. expression",
  col=orange_fun,
  row_split=split,
  cluster_row_slices=FALSE,
  cluster_rows=FALSE,
  cluster_columns=FALSE,
  show_row_names=FALSE,
  show_row_dend=FALSE,
  row_gap=unit(0,"mm"),
  column_names_rot=45,
  width=unit(32,"mm"),
  use_raster=TRUE
)

h2 <- Heatmap(
  atac_plot,
  name="scATACseq\navg. accessibility",
  col=blue_fun,
  row_split=split,
  cluster_row_slices=FALSE,
  cluster_rows=FALSE,
  cluster_columns=FALSE,
  show_row_names=FALSE,
  show_row_dend=FALSE,
  row_gap=unit(0,"mm"),
  column_names_rot=45,
  width=unit(32,"mm"),
  use_raster=TRUE
)

png(
  "output/supplemental_figure2/figures/FigureS2E_RNA_ATAC_heatmap.png",
  width=1800,
  height=1900,
  res=300
)

draw(h1 + h2)
dev.off()

pdf(
  "output/supplemental_figure2/figures/FigureS2E_RNA_ATAC_heatmap.pdf",
  width=6,
  height=7
)

draw(h1 + h2)
dev.off()
