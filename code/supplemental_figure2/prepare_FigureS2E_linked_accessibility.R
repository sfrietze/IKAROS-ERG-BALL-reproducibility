suppressPackageStartupMessages({
  library(rtracklayer)
  library(GenomicRanges)
})

args <- commandArgs(trailingOnly=TRUE)

if (length(args) != 2) {
  stop(
    "Usage: Rscript prepare_FigureS2E_linked_accessibility.R ",
    "<pseudobulk_bigwig_dir> <region_to_gene_adj.tsv>"
  )
}

bw_dir <- args[1]
links_file <- args[2]

rna_file <- "data/figure2/multiome/SFig2E_RNA_scaled.tsv"

stages <- c("HSC", "CLP", "Pro_B", "Pre_Bl", "Pre_Bs", "Immature_B")
labels <- c("HSC", "CLP", "ProB", "PreBI", "PreBII", "Imm. B")

rna <- read.delim(rna_file, row.names=1, check.names=FALSE)
genes <- rownames(rna)

links <- read.delim(links_file, stringsAsFactors=FALSE)
links <- links[links$target %in% genes, ]

m <- regexec("^([^:]+):([0-9]+)-([0-9]+)$", links$region)
p <- regmatches(links$region, m)

links$chr <- vapply(p, `[`, character(1), 2)
links$start <- as.integer(vapply(p, `[`, character(1), 3))
links$end <- as.integer(vapply(p, `[`, character(1), 4))

keep <- is.finite(links$start) &
        is.finite(links$end) &
        is.finite(links$importance)

links <- links[keep, ]

regions <- GRanges(
  seqnames=links$chr,
  ranges=IRanges(links$start, links$end)
)

cat("Genes:", length(genes), "\n")
cat("Genes with linked regions:", length(unique(links$target)), "\n")
cat("Linked regions:", nrow(links), "\n")

atac <- matrix(
  NA_real_,
  nrow=length(genes),
  ncol=length(stages),
  dimnames=list(genes, stages)
)

for (stage in stages) {

  message("Processing ", stage)

  bw <- import(
    file.path(bw_dir, paste0(stage, ".bw")),
    format="BigWig"
  )

  hits <- findOverlaps(regions, bw, ignore.strand=TRUE)

  q <- queryHits(hits)
  s <- subjectHits(hits)

  ov_start <- pmax(start(regions)[q], start(bw)[s])
  ov_end   <- pmin(end(regions)[q], end(bw)[s])
  ov_width <- ov_end - ov_start + 1

  weighted_signal <- score(bw)[s] * ov_width

  region_sum <- numeric(length(regions))
  region_sum <- rowsum(
    weighted_signal,
    group=q,
    reorder=FALSE
  )[,1] |>
    (\(x) {
      z <- numeric(length(regions))
      z[as.integer(rownames(rowsum(
        weighted_signal,
        group=q,
        reorder=FALSE
      )))] <- x
      z
    })()

  region_signal <- region_sum / width(regions)

  tmp <- data.frame(
    gene=links$target,
    signal=region_signal,
    importance=links$importance
  )

  for (gene in genes) {

    x <- tmp[tmp$gene == gene, ]

    if (nrow(x) == 0)
      next

    good <- is.finite(x$signal) &
            is.finite(x$importance) &
            x$importance > 0

    if (any(good)) {
      atac[gene, stage] <- weighted.mean(
        x$signal[good],
        x$importance[good]
      )
    }
  }

  rm(bw, hits)
  gc()

  message("Finished ", stage)
}

scale01 <- function(x) {
  if (all(is.na(x)))
    return(rep(0, length(x)))

  r <- range(x, na.rm=TRUE)

  if (!all(is.finite(r)) || diff(r) == 0)
    return(rep(0, length(x)))

  (x-r[1])/diff(r)
}

atac_scaled <- t(apply(atac, 1, scale01))
atac_scaled[is.na(atac_scaled)] <- 0

write.table(
  atac_scaled,
  "data/figure2/multiome/SFig2E_ATAC_linked_scaled.tsv",
  sep="\t",
  quote=FALSE,
  col.names=NA
)

rna <- as.matrix(rna[, c(
  "HSC", "CLP", "Pro B", "Pre Bl", "Pre Bs", "Immature B"
)])

colnames(rna) <- labels
colnames(atac_scaled) <- labels

orange_fun <- colorRamp2(
  c(0, 0.5, 1),
  c("#fff5eb", "#fdae6b", "#ff8c1a")
)

blue_fun <- colorRamp2(
  c(0, 0.5, 1),
  c("#f7fbff", "#9ecae1", "#4682b4")
)

h1 <- Heatmap(
  rna,
  name="scRNAseq\navg. expression",
  col=orange_fun,
  cluster_rows=FALSE,
  cluster_columns=FALSE,
  show_row_names=FALSE,
  column_names_rot=45,
  width=unit(32, "mm"),
  use_raster=TRUE
)

h2 <- Heatmap(
  atac_scaled,
  name="scATACseq\navg. accessibility",
  col=blue_fun,
  cluster_rows=FALSE,
  cluster_columns=FALSE,
  show_row_names=FALSE,
  column_names_rot=45,
  width=unit(32, "mm"),
  use_raster=TRUE
)

png(
  "/tmp/SFig2E_RNA_ATAC_linked_test.png",
  width=1800,
  height=1900,
  res=300
)

draw(h1 + h2)
dev.off()

pdf(
  "/tmp/SFig2E_RNA_ATAC_linked_test.pdf",
  width=6,
  height=7
)

draw(h1 + h2)
dev.off()

cat("DONE\n")
