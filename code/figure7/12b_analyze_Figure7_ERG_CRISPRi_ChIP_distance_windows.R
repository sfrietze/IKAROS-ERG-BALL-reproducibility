#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
})

chip_file <- "output/supplemental_tables/TableS7_ChIP_consensus_peaks.tsv.gz"
txdb_file <- "output/figure3/derived/gencode.v36.txdb.sqlite"
de_file <- "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
out_dir <- "output/figure7/source_data"

chip <- fread(chip_file)
de <- fread(de_file)

chip <- chip[toupper(factor) == "ERG"]

chip[, peak_state := fifelse(
  tolower(overlap_class) == "shared",
  "shared",
  fifelse(
    toupper(condition) == "CON",
    "CON_specific",
    "IK1_specific"
  )
)]

peaks <- GRanges(
  seqnames = chip$chrom,
  ranges = IRanges(
    start = chip$start,
    end = chip$end
  )
)

mcols(peaks)$peak_id <- chip$peak_id
mcols(peaks)$peak_state <- chip$peak_state

txdb <- AnnotationDbi::loadDb(txdb_file)
gene_gr <- genes(txdb)

gene_ids <- sub("\\..*$", "", names(gene_gr))

gene_tss <- promoters(
  gene_gr,
  upstream = 0,
  downstream = 1
)

names(gene_tss) <- gene_ids

nearest <- distanceToNearest(
  gene_tss,
  peaks,
  ignore.strand = TRUE
)

nearest_dt <- data.table(
  gene_id = names(gene_tss)[queryHits(nearest)],
  nearest_peak_id = mcols(peaks)$peak_id[subjectHits(nearest)],
  nearest_peak_state = mcols(peaks)$peak_state[subjectHits(nearest)],
  nearest_peak_distance = mcols(nearest)$distance
)

count_window <- function(window) {

  expanded <- resize(
    gene_tss,
    width = 2 * window + 1,
    fix = "center"
  )

  hits <- findOverlaps(
    expanded,
    peaks,
    ignore.strand = TRUE
  )

  h <- data.table(
    gene_id = names(gene_tss)[queryHits(hits)],
    peak_id = mcols(peaks)$peak_id[subjectHits(hits)],
    peak_state = mcols(peaks)$peak_state[subjectHits(hits)]
  )

  out <- h[
    ,
    .(
      n_peaks = uniqueN(peak_id),
      n_shared = uniqueN(
        peak_id[peak_state == "shared"]
      ),
      n_CON_specific = uniqueN(
        peak_id[peak_state == "CON_specific"]
      ),
      n_IK1_specific = uniqueN(
        peak_id[peak_state == "IK1_specific"]
      )
    ),
    by = gene_id
  ]

  setnames(
    out,
    c(
      "n_peaks",
      "n_shared",
      "n_CON_specific",
      "n_IK1_specific"
    ),
    paste0(
      c(
        "n_peaks_",
        "n_shared_",
        "n_CON_specific_",
        "n_IK1_specific_"
      ),
      window / 1000,
      "kb"
    )
  )

  out
}

w2 <- count_window(2000)
w10 <- count_window(10000)
w100 <- count_window(100000)

genes <- unique(
  de[
    ,
    .(
      gene_id,
      gene_name,
      log2FoldChange,
      padj,
      significant
    )
  ]
)

genes[, gene_id := sub("\\..*$", "", gene_id)]

z <- merge(
  genes,
  nearest_dt,
  by = "gene_id",
  all.x = TRUE
)

z <- merge(z, w2, by = "gene_id", all.x = TRUE)
z <- merge(z, w10, by = "gene_id", all.x = TRUE)
z <- merge(z, w100, by = "gene_id", all.x = TRUE)

count_cols <- grep("^n_", names(z), value = TRUE)

for (cc in count_cols) {
  set(
    z,
    i = which(is.na(z[[cc]])),
    j = cc,
    value = 0L
  )
}

z[, ERG_within_2kb := n_peaks_2kb > 0]
z[, ERG_within_10kb := n_peaks_10kb > 0]
z[, ERG_within_100kb := n_peaks_100kb > 0]

fwrite(
  z,
  file.path(
    out_dir,
    "Figure7_ERG_CRISPRi_ChIP_distance_windows.tsv.gz"
  ),
  sep = "\t"
)

cat("\n===== ITGA6 =====\n")
print(
  z[
    gene_name == "ITGA6"
  ]
)

cat("\n===== DEG COUNTS BY DISTANCE =====\n")
print(
  z[
    significant == TRUE,
    .(
      total_DEGs = .N,
      within_2kb = sum(ERG_within_2kb),
      within_10kb = sum(ERG_within_10kb),
      within_100kb = sum(ERG_within_100kb)
    )
  ]
)

cat("\nDistance-window analysis complete.\n")
