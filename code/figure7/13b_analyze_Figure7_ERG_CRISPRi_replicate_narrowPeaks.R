#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
})

de_file <- "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
txdb_file <- "output/figure3/derived/gencode.v36.txdb.sqlite"
outdir <- "output/figure7/source_data"

peak_files <- c(
  CON_rep1 =
    "data/figure3/erg/CTRL_ERG_rep1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed",
  CON_rep2 =
    "data/figure3/erg/CTRL_ERG_rep2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed",
  IK1_rep1 =
    "data/figure3/erg/IK1_ERG_rep1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed",
  IK1_rep2 =
    "data/figure3/erg/IK1_ERG_rep2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed"
)

stopifnot(
  file.exists(de_file),
  file.exists(txdb_file),
  all(file.exists(peak_files))
)

## ------------------------------------------------------------
## ERG CRISPRi differential expression
## ------------------------------------------------------------

de <- fread(de_file)

stopifnot(
  all(c(
    "gene_id",
    "gene_name",
    "log2FoldChange",
    "padj",
    "significant"
  ) %in% names(de))
)

de[
  ,
  gene_id := sub("\\..*$", "", gene_id)
]

de[
  ,
  direction := fifelse(
    significant & log2FoldChange < 0,
    "Down",
    fifelse(
      significant & log2FoldChange > 0,
      "Up",
      "NS"
    )
  )
]

## ------------------------------------------------------------
## Same all-gene TSS universe as existing Figure 7 analysis
## ------------------------------------------------------------

txdb <- AnnotationDbi::loadDb(txdb_file)

gene_gr <- genes(txdb)
gene_ids <- sub("\\..*$", "", names(gene_gr))

gene_tss <- promoters(
  gene_gr,
  upstream = 0,
  downstream = 1
)

## ------------------------------------------------------------
## Read each raw replicate narrowPeak and assign every peak
## to nearest TSS among ALL GENCODE genes.
##
## BED/narrowPeak coordinates are 0-based half-open, hence +1.
## ------------------------------------------------------------

map_one_replicate <- function(label, f) {

  z <- fread(f, header = FALSE)

  stopifnot(
    ncol(z) >= 3L,
    nrow(z) > 0L
  )

  peaks <- GRanges(
    seqnames = z[[1]],
    ranges = IRanges(
      start = as.integer(z[[2]]) + 1L,
      end = as.integer(z[[3]])
    )
  )

  hits <- distanceToNearest(
    peaks,
    gene_tss,
    ignore.strand = TRUE
  )

  ans <- data.table(
    replicate = label,
    peak_index = queryHits(hits),
    gene_index = subjectHits(hits),
    distance_to_TSS = mcols(hits)$distance
  )

  ans[
    ,
    gene_id := gene_ids[gene_index]
  ]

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
    map_one_replicate,
    names(peak_files),
    unname(peak_files)
  )
)

## ------------------------------------------------------------
## Gene-level replicate calls
## ------------------------------------------------------------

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
    CON_any = CON_rep1 | CON_rep2,
    CON_both = CON_rep1 & CON_rep2,
    IK1_any = IK1_rep1 | IK1_rep2,
    IK1_both = IK1_rep1 & IK1_rep2,
    any_replicate =
      CON_rep1 | CON_rep2 |
      IK1_rep1 | IK1_rep2
  )
]

## Minimum TSS distance within each replicate
distances <- dcast(
  peak_gene[
    ,
    .(
      min_distance_to_TSS =
        min(distance_to_TSS, na.rm = TRUE)
    ),
    by = .(gene_id, replicate)
  ],
  gene_id ~ replicate,
  value.var = "min_distance_to_TSS"
)

setnames(
  distances,
  old = names(peak_files),
  new = paste0(
    "min_distance_",
    names(peak_files)
  ),
  skip_absent = TRUE
)

gene_calls <- merge(
  gene_calls,
  distances,
  by = "gene_id",
  all.x = TRUE
)

## ------------------------------------------------------------
## Merge calls onto expression results
## ------------------------------------------------------------

res <- merge(
  de,
  gene_calls,
  by = "gene_id",
  all.x = TRUE
)

call_cols <- c(
  names(peak_files),
  "CON_any",
  "CON_both",
  "IK1_any",
  "IK1_both",
  "any_replicate"
)

for (nm in call_cols) {
  set(
    res,
    which(is.na(res[[nm]])),
    nm,
    FALSE
  )
}

## ------------------------------------------------------------
## DEG summary
## ------------------------------------------------------------

deg <- res[
  significant == TRUE &
  direction %chin% c("Down", "Up")
]

cat("\n===== ERG CRISPRI DEGS =====\n")
print(
  deg[
    ,
    .N,
    by = direction
  ][order(direction)]
)
cat("Total:", nrow(deg), "\n")

definitions <- c(
  "CON_rep1",
  "CON_rep2",
  "CON_any",
  "CON_both",
  "IK1_rep1",
  "IK1_rep2",
  "IK1_any",
  "IK1_both",
  "any_replicate"
)

summary <- rbindlist(
  lapply(
    c("All", "Down", "Up"),
    function(dr) {

      d <- if (dr == "All") {
        deg
      } else {
        deg[direction == dr]
      }

      rbindlist(
        lapply(
          definitions,
          function(v) {
            n <- sum(d[[v]], na.rm = TRUE)

            data.table(
              direction = dr,
              peak_definition = v,
              bound_DEGs = n,
              total_DEGs = nrow(d),
              percent = 100 * n / nrow(d)
            )
          }
        )
      )
    }
  )
)

cat("\n===== ERG REPLICATE NARROWPEAK BINDING =====\n")
print(summary)

## ------------------------------------------------------------
## Also show replicate patterns among DEGs
## ------------------------------------------------------------

patterns <- deg[
  ,
  .N,
  by = .(
    direction,
    CON_rep1,
    CON_rep2,
    IK1_rep1,
    IK1_rep2
  )
][order(direction, -N)]

cat("\n===== REPLICATE PATTERNS =====\n")
print(patterns)

## ------------------------------------------------------------
## Outputs
## ------------------------------------------------------------

fwrite(
  summary,
  file.path(
    outdir,
    "Figure7_ERG_CRISPRi_replicate_narrowPeak_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  deg,
  file.path(
    outdir,
    "Figure7_ERG_CRISPRi_replicate_narrowPeak_DEGs.tsv.gz"
  ),
  sep = "\t",
  compress = "gzip"
)

fwrite(
  peak_gene,
  file.path(
    outdir,
    "Figure7_ERG_replicate_narrowPeak_to_nearest_gene.tsv.gz"
  ),
  sep = "\t",
  compress = "gzip"
)

cat("\nReplicate narrowPeak analysis complete.\n")
