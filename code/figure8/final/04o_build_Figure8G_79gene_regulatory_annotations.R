#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
})

genes_file <- "output/figure8/final/source_data/Figure7_IK1_ERG_gene_classification.tsv.gz"
de_file    <- "output/figure8/source_data/Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
txdb_file  <- "output/figure3/derived/gencode.v36.txdb.sqlite"
dar_file   <- "output/figure3/source_data/Figure3_MXP5_DARs.tsv"
loop_file  <- "output/figure7/final/source_data/Figure7C_promoter_linked_differential_loops.tsv"

erg_files <- c(
  "data/figure3/erg/CTRL_ERG_rep1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed",
  "data/figure3/erg/CTRL_ERG_rep2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed",
  "data/figure3/erg/IK1_ERG_rep1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed",
  "data/figure3/erg/IK1_ERG_rep2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed"
)

ik_files <- c(
  "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/CTRL_r1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",
  "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/CTRL_r2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",
  "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/IK1_r1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",
  "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/IK1_r2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak"
)

g79 <- fread(genes_file)

keep_classes <- c(
  "IK1 down / ERG loss down / ERG rescue up",
  "IK1 up / ERG loss up / ERG rescue down",
  "Opposite IK1 down / ERG up / rescued down",
  "Opposite IK1 up / ERG down / rescued up",
  "ERG-specific down / rescued up",
  "ERG-specific up / rescued down"
)

g79 <- g79[
  mechanistic_class %chin% keep_classes
]

if (nrow(g79) != 79L) {
  stop("Expected 79 genes; found ", nrow(g79))
}

de  <- fread(de_file)
de[, gene_id := sub("\\..*$", "", gene_id)]

## gene symbol -> Ensembl IDs
gene_map <- unique(
  de[gene_name %chin% g79$gene_name, .(gene_name, gene_id)]
)

## Build ±100 kb windows around TSS
txdb <- AnnotationDbi::loadDb(txdb_file)
gene_gr <- genes(txdb)

tss <- promoters(
  gene_gr,
  upstream = 0,
  downstream = 1
)

names(tss) <- sub("\\..*$", "", names(tss))

keep <- names(tss) %chin% gene_map$gene_id
tss <- tss[keep]

mcols(tss)$gene_id <- names(tss)

tss_dt <- data.table(
  gene_id = mcols(tss)$gene_id,
  chr = as.character(seqnames(tss)),
  tss = start(tss)
)

tss_dt <- merge(
  tss_dt,
  gene_map,
  by = "gene_id"
)

windows <- GRanges(
  seqnames = tss_dt$chr,
  ranges = IRanges(
    pmax(1L, tss_dt$tss - 100000L),
    tss_dt$tss + 100000L
  )
)

mcols(windows)$gene_name <- tss_dt$gene_name

read_np <- function(f) {
  z <- fread(f, header = FALSE)
  GRanges(
    seqnames = z[[1]],
    ranges = IRanges(
      as.integer(z[[2]]) + 1L,
      as.integer(z[[3]])
    )
  )
}

genes_with_overlap <- function(features) {
  h <- findOverlaps(
    windows,
    features,
    ignore.strand = TRUE
  )

  unique(
    mcols(windows)$gene_name[queryHits(h)]
  )
}

## Peak in ANY replicate within ±100 kb of TSS
erg_names <- unique(unlist(
  lapply(erg_files, function(f) {
    genes_with_overlap(read_np(f))
  })
))

ik_names <- unique(unlist(
  lapply(ik_files, function(f) {
    genes_with_overlap(read_np(f))
  })
))

## Significant DAR within ±100 kb of TSS
dar <- fread(dar_file)
dar <- dar[!is.na(padj) & padj < 0.05]

dar_gr <- GRanges(
  seqnames = dar$chr,
  ranges = IRanges(
    dar$start,
    dar$end
  )
)

dar_names <- genes_with_overlap(dar_gr)

## Existing promoter-linked differential H3K27ac HiChIP loops
loops <- fread(loop_file)
loop_names <- unique(loops$gene)

ann <- unique(g79[, .(gene_name)])

ann[, ERG_peak := gene_name %chin% erg_names]
ann[, IKAROS_peak := gene_name %chin% ik_names]
ann[, DAR := gene_name %chin% dar_names]
ann[, differential_HiChIP_loop := gene_name %chin% loop_names]

ann[
  ,
  TF_binding := fifelse(
    ERG_peak & IKAROS_peak, "Both",
    fifelse(
      ERG_peak, "ERG",
      fifelse(IKAROS_peak, "IKAROS", "None")
    )
  )
]

cat("\n===== 79-GENE REGULATORY ANNOTATIONS (ANY FEATURE WITHIN +/-100 kb TSS) =====\n")

print(
  ann[, .(
    genes = .N,
    ERG_peak = sum(ERG_peak),
    IKAROS_peak = sum(IKAROS_peak),
    both_TFs = sum(ERG_peak & IKAROS_peak),
    DAR = sum(DAR),
    differential_HiChIP_loop = sum(differential_HiChIP_loop)
  )]
)

cat("\n===== CD34 CHECK =====\n")
print(ann[gene_name == "CD34"])

fwrite(
  ann,
  "output/figure8/final/source_data/Figure8G_79gene_regulatory_annotations.tsv",
  sep = "\t"
)
