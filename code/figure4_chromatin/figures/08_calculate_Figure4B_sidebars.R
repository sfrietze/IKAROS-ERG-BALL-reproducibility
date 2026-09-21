#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
})

bed_dir <- "output/figure4_chromatin/figure4b_peak_groups"

bed_files <- c(
  C1 = file.path(bed_dir, "IKAROS_CON_only.bed"),
  C2 = file.path(bed_dir, "IKAROS_IK1_only.bed"),
  C3 = file.path(bed_dir, "IKAROS_shared.bed"),
  C4 = file.path(bed_dir, "ERG_CON_only.bed"),
  C5 = file.path(bed_dir, "ERG_IK1_only.bed"),
  C6 = file.path(bed_dir, "ERG_shared.bed")
)

deg_file <- "output/figure4_chromatin/source_data/Figure4_MXP5_DEGs.tsv"
dar_file <- "output/figure4_chromatin/source_data/Figure4_MXP5_DARs.tsv"
gene_coord_file <- "output/figure4_chromatin/derived/gencode.v36_gene_coordinates.tsv"

stopifnot(
  all(file.exists(bed_files)),
  file.exists(deg_file),
  file.exists(dar_file),
  file.exists(gene_coord_file)
)

groups <- lapply(bed_files, import)

deg <- fread(deg_file)
dar <- fread(dar_file)
genes <- fread(gene_coord_file)

deg_up <- deg[log2FoldChange > 1]
deg_down <- deg[log2FoldChange < -1]

genes_up <- genes[gene_name %in% deg_up$Gene]
genes_down <- genes[gene_name %in% deg_down$Gene]

deg_up_gr <- GRanges(
  seqnames = genes_up$chr,
  ranges = IRanges(genes_up$start, genes_up$end),
  gene = genes_up$gene_name
)

deg_down_gr <- GRanges(
  seqnames = genes_down$chr,
  ranges = IRanges(genes_down$start, genes_down$end),
  gene = genes_down$gene_name
)

dar_open <- dar[log2FoldChange > 1]
dar_closed <- dar[log2FoldChange < -1]

dar_open_gr <- GRanges(
  seqnames = dar_open$chr,
  ranges = IRanges(dar_open$start, dar_open$end)
)

dar_closed_gr <- GRanges(
  seqnames = dar_closed$chr,
  ranges = IRanges(dar_closed$start, dar_closed$end)
)

count_hits <- function(x, y) {
  suppressWarnings(
    length(findOverlaps(x, y, ignore.strand = TRUE))
  )
}

counts <- rbindlist(
  lapply(names(groups), function(cl) {
    gr <- groups[[cl]]

    data.table(
      Cluster = cl,
      Type = c("DAR", "DAR", "DEG", "DEG"),
      Status = c("OPEN", "CLOSED", "UPREGULATED", "DOWNREGULATED"),
      Count = c(
        count_hits(gr, dar_open_gr),
        count_hits(gr, dar_closed_gr),
        count_hits(gr, deg_up_gr),
        count_hits(gr, deg_down_gr)
      )
    )
  })
)

out_file <- "output/figure4_chromatin/source_data/Figure4B_DAR_DEG_overlap_counts.tsv"

fwrite(
  counts,
  out_file,
  sep = "\t"
)

print(counts)
