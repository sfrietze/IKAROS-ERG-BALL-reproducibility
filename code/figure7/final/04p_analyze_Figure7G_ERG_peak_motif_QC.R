#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
})

class_file <- "output/figure7/final/source_data/Figure7G_79gene_IK1_ERG_threeway_heatmap.tsv"
de_file <- "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
txdb_file <- "output/figure3/derived/gencode.v36.txdb.sqlite"

erg_files <- c(
  CON_rep1 = "data/figure3/erg/CTRL_ERG_rep1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed",
  CON_rep2 = "data/figure3/erg/CTRL_ERG_rep2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed"
)

stopifnot(
  file.exists(class_file),
  file.exists(de_file),
  file.exists(txdb_file),
  all(file.exists(erg_files))
)

d <- fread(class_file)
de <- fread(de_file)
de[, gene_id := sub("\\..*$", "", gene_id)]

gene_map <- unique(
  de[
    gene_name %chin% d$gene_name,
    .(gene_name, gene_id)
  ]
)

txdb <- AnnotationDbi::loadDb(txdb_file)

g <- genes(txdb)
names(g) <- sub("\\..*$", "", names(g))

tss <- promoters(
  g,
  upstream = 0,
  downstream = 1
)

keep <- names(tss) %chin% gene_map$gene_id
tss <- tss[keep]

tss_dt <- data.table(
  gene_id = names(tss),
  chr = as.character(seqnames(tss)),
  tss = start(tss)
)

tss_dt <- merge(
  tss_dt,
  gene_map,
  by = "gene_id"
)

tss_dt <- merge(
  tss_dt,
  unique(d[, .(gene_name, mechanistic_class)]),
  by = "gene_name"
)

gene_windows <- GRanges(
  seqnames = tss_dt$chr,
  ranges = IRanges(
    pmax(1L, tss_dt$tss - 100000L),
    tss_dt$tss + 100000L
  )
)

mcols(gene_windows)$gene_name <- tss_dt$gene_name
mcols(gene_windows)$mechanistic_class <- tss_dt$mechanistic_class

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

peak_gene_list <- lapply(
  names(erg_files),
  function(rep) {

    gr <- read_np(erg_files[[rep]])

    h <- GenomicRanges::findOverlaps(
      gr,
      gene_windows,
      ignore.strand = TRUE
    )

    qi <- queryHits(h)
    si <- subjectHits(h)

    data.table(
      replicate = rep,
      peak_id = paste0(
        as.character(seqnames(gr))[qi], ":",
        start(gr)[qi], "-",
        end(gr)[qi]
      ),
      chr = as.character(seqnames(gr))[qi],
      peak_start = start(gr)[qi],
      peak_end = end(gr)[qi],
      gene_name = mcols(gene_windows)$gene_name[si],
      mechanistic_class =
        mcols(gene_windows)$mechanistic_class[si]
    )
  }
)

peak_gene <- rbindlist(
  peak_gene_list,
  use.names = TRUE
)

qc <- peak_gene[
  ,
  .(
    genes_with_peak = uniqueN(gene_name),
    peak_gene_links = .N,
    unique_replicate_peaks =
      uniqueN(paste(replicate, peak_id))
  ),
  by = mechanistic_class
][order(-genes_with_peak)]

cat("\n===== CONTROL ERG PEAK MOTIF QC =====\n")
print(qc)

cat("\n===== BY REPLICATE =====\n")

print(
  peak_gene[
    ,
    .(
      genes_with_peak = uniqueN(gene_name),
      unique_peaks = uniqueN(peak_id)
    ),
    by = .(mechanistic_class, replicate)
  ][order(mechanistic_class, replicate)]
)

cat("\n===== OPPOSITE CLASSES =====\n")
print(
  qc[
    grepl("^Opposite", mechanistic_class)
  ]
)

fwrite(
  peak_gene,
  "output/figure7/final/source_data/Figure7G_ERG_control_peak_motif_QC.tsv",
  sep = "\t"
)
