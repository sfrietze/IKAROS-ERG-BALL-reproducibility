#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
})

class_file <- "output/figure7/final/source_data/Figure7_IK1_ERG_gene_classification.tsv.gz"
txdb_file  <- "output/figure3/derived/gencode.v36.txdb.sqlite"
outdir     <- "output/figure7/source_data"

peak_files <- c(
  CON_rep1 = "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/CTRL_r1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",
  CON_rep2 = "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/CTRL_r2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",
  IK1_rep1 = "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/IK1_r1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",
  IK1_rep2 = "/slipstream_old/home/hanapaculova/IK1_ChIP-seq_2/data/IK1_r2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak"
)

stopifnot(
  file.exists(class_file),
  file.exists(txdb_file),
  all(file.exists(peak_files))
)

x <- fread(class_file)

de <- fread(
  "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
)

de[, gene_id := sub("\\..*$", "", gene_id)]

gene_map <- de[
  !is.na(gene_name) &
  gene_name != "" &
  significant == TRUE,
  .(
    gene_name,
    gene_id,
    ERG_log2FC_map = log2FoldChange
  )
]

x <- merge(
  x,
  gene_map,
  by = "gene_name",
  all.x = TRUE,
  allow.cartesian = TRUE
)

x <- x[
  is.na(ERG_log2FC) |
  abs(ERG_log2FC - ERG_log2FC_map) < 1e-8
]

x[, ERG_log2FC_map := NULL]

x <- x[
  IK1_ERG_class %chin% c("Concordant down", "Concordant up")
]

stopifnot(
  nrow(x) == 120L,
  !anyNA(x$gene_id)
)

x[
  ,
  direction := fifelse(
    IK1_ERG_class == "Concordant down",
    "Down",
    "Up"
  )
]

cat("Concordant genes:", nrow(x), "\n")
print(x[, .N, by = direction])

txdb <- AnnotationDbi::loadDb(txdb_file)

gene_gr <- genes(txdb)
gene_ids <- sub("\\..*$", "", names(gene_gr))

gene_tss <- promoters(
  gene_gr,
  upstream = 0,
  downstream = 1
)

map_one <- function(label, f) {

  z <- fread(f, header = FALSE)

  peaks <- GRanges(
    seqnames = z[[1]],
    ranges = IRanges(
      start = as.integer(z[[2]]) + 1L,
      end   = as.integer(z[[3]])
    )
  )

  hits <- distanceToNearest(
    peaks,
    gene_tss,
    ignore.strand = TRUE
  )

  ans <- data.table(
    replicate = label,
    gene_id = gene_ids[subjectHits(hits)],
    distance_to_TSS = mcols(hits)$distance
  )

  cat(
    label,
    ":",
    length(peaks),
    "narrowPeaks ->",
    uniqueN(ans$gene_id),
    "nearest genes\n"
  )

  ans
}

peak_gene <- rbindlist(
  Map(
    map_one,
    names(peak_files),
    unname(peak_files)
  )
)

gene_calls <- dcast(
  unique(
    peak_gene[
      ,
      .(gene_id, replicate, bound = TRUE)
    ]
  ),
  gene_id ~ replicate,
  value.var = "bound",
  fill = FALSE
)

for (nm in names(peak_files)) {
  if (!nm %in% names(gene_calls)) {
    gene_calls[, (nm) := FALSE]
  }
}

gene_calls[
  ,
  `:=`(
    CON_any  = CON_rep1 | CON_rep2,
    CON_both = CON_rep1 & CON_rep2,
    IK1_any  = IK1_rep1 | IK1_rep2,
    IK1_both = IK1_rep1 & IK1_rep2
  )
]

res <- merge(
  x,
  gene_calls,
  by = "gene_id",
  all.x = TRUE
)

call_cols <- c(
  "CON_rep1",
  "CON_rep2",
  "CON_any",
  "CON_both",
  "IK1_rep1",
  "IK1_rep2",
  "IK1_any",
  "IK1_both"
)

for (nm in call_cols) {
  set(
    res,
    which(is.na(res[[nm]])),
    nm,
    FALSE
  )
}

summary <- rbindlist(
  lapply(
    c("All", "Down", "Up"),
    function(dr) {

      d <- if (dr == "All") res else res[direction == dr]

      rbindlist(
        lapply(
          call_cols,
          function(v) {
            n <- sum(d[[v]], na.rm = TRUE)

            data.table(
              direction = dr,
              peak_definition = v,
              bound_genes = n,
              total_genes = nrow(d),
              percent = 100 * n / nrow(d)
            )
          }
        )
      )
    }
  )
)

cat("\n===== IKAROS REPLICATE NARROWPEAK BINDING =====\n")
print(summary)

fwrite(
  summary,
  file.path(
    outdir,
    "Figure7_120gene_IKAROS_replicate_narrowPeak_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  res,
  file.path(
    outdir,
    "Figure7_120gene_IKAROS_replicate_narrowPeak_genes.tsv.gz"
  ),
  sep = "\t",
  compress = "gzip"
)

cat("\nIKAROS replicate binding analysis complete.\n")
