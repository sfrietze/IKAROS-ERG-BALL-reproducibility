#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
})

class_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

chip_file <- "output/supplemental_tables/TableS7_ChIP_consensus_peaks.tsv.gz"
txdb_file <- "output/figure3/derived/gencode.v36.txdb.sqlite"

outdir <- "output/figure7/final/source_data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cls <- fread(class_file)
chip <- fread(chip_file)

genes38 <- cls[
  IK1_ERG_class %chin% c(
    "Concordant down",
    "Concordant up"
  ) &
  rescue_high_expected == TRUE
]

stopifnot(nrow(genes38) == 38)

chip <- chip[
  toupper(factor) == "ERG"
]

chip[
  ,
  peak_state := fifelse(
    tolower(overlap_class) == "shared",
    "shared",
    fifelse(
      toupper(condition) == "CON",
      "CON_specific",
      fifelse(
        toupper(condition) == "IK1",
        "IK1_specific",
        NA_character_
      )
    )
  )
]

stopifnot(!anyNA(chip$peak_state))

peaks <- GRanges(
  seqnames = chip$chrom,
  ranges = IRanges(
    start = chip$start,
    end = chip$end
  )
)

mcols(peaks)$peak_id <- chip$peak_id
mcols(peaks)$peak_state <- chip$peak_state
mcols(peaks)$condition <- chip$condition

txdb <- AnnotationDbi::loadDb(txdb_file)

gene_gr <- genes(txdb)
gene_ids <- sub("\\..*$", "", names(gene_gr))

mcols(gene_gr)$gene_id_clean <- gene_ids

tss <- promoters(
  gene_gr,
  upstream = 0,
  downstream = 1
)

mcols(tss)$gene_id_clean <- gene_ids

nearest_hits <- distanceToNearest(
  peaks,
  tss,
  ignore.strand = TRUE
)

nearest <- data.table(
  peak_index = queryHits(nearest_hits),
  gene_index = subjectHits(nearest_hits),
  distance_to_TSS = mcols(nearest_hits)$distance
)

nearest[
  ,
  `:=`(
    peak_id = mcols(peaks)$peak_id[peak_index],
    peak_state = mcols(peaks)$peak_state[peak_index],
    gene_id = mcols(tss)$gene_id_clean[gene_index]
  )
]

nearest_gene <- nearest[
  ,
  .(
    nearest_ERG_peak_count = uniqueN(peak_id),
    nearest_min_distance_to_TSS = min(
      distance_to_TSS,
      na.rm = TRUE
    ),
    nearest_shared = any(
      peak_state == "shared"
    ),
    nearest_CON_specific = any(
      peak_state == "CON_specific"
    ),
    nearest_IK1_specific = any(
      peak_state == "IK1_specific"
    )
  ),
  by = gene_id
]

make_window <- function(bp, label) {

  window_gr <- promoters(
    gene_gr,
    upstream = bp,
    downstream = bp
  )

  mcols(window_gr)$gene_id_clean <- gene_ids

  h <- findOverlaps(
    peaks,
    window_gr,
    ignore.strand = TRUE
  )

  if (length(h) == 0L) {
    return(
      data.table(
        gene_id = character(),
        peak_count = integer(),
        shared = logical(),
        CON_specific = logical(),
        IK1_specific = logical()
      )
    )
  }

  dt <- data.table(
    peak_index = queryHits(h),
    gene_index = subjectHits(h)
  )

  dt[
    ,
    `:=`(
      peak_id = mcols(peaks)$peak_id[peak_index],
      peak_state = mcols(peaks)$peak_state[peak_index],
      gene_id = mcols(window_gr)$gene_id_clean[gene_index]
    )
  ]

  out <- dt[
    ,
    .(
      peak_count = uniqueN(peak_id),
      shared = any(peak_state == "shared"),
      CON_specific = any(peak_state == "CON_specific"),
      IK1_specific = any(peak_state == "IK1_specific")
    ),
    by = gene_id
  ]

  setnames(
    out,
    c(
      "peak_count",
      "shared",
      "CON_specific",
      "IK1_specific"
    ),
    paste0(
      c(
        "ERG_peak_count_",
        "ERG_shared_",
        "ERG_CON_specific_",
        "ERG_IK1_specific_"
      ),
      label
    )
  )

  out
}

w2 <- make_window(2000, "2kb")
w10 <- make_window(10000, "10kb")
w50 <- make_window(50000, "50kb")
w100 <- make_window(100000, "100kb")

ann <- Reduce(
  function(a, b) merge(
    a,
    b,
    by = "gene_id",
    all = TRUE
  ),
  list(
    nearest_gene,
    w2,
    w10,
    w50,
    w100
  )
)

for (v in grep("^ERG_peak_count_", names(ann), value = TRUE)) {
  ann[is.na(get(v)), (v) := 0L]
}

for (v in grep("^ERG_(shared|CON_specific|IK1_specific)_", names(ann), value = TRUE)) {
  ann[is.na(get(v)), (v) := FALSE]
}

ann[
  ,
  `:=`(
    ERG_within_2kb = ERG_peak_count_2kb > 0,
    ERG_within_10kb = ERG_peak_count_10kb > 0,
    ERG_within_50kb = ERG_peak_count_50kb > 0,
    ERG_within_100kb = ERG_peak_count_100kb > 0
  )
]

gene_map <- data.table(
  gene_id = sub("\\..*$", "", names(gene_gr)),
  gene_name = mcols(gene_gr)$gene_name
)

if (!"gene_name" %in% names(gene_map) || all(is.na(gene_map$gene_name))) {

  suppressPackageStartupMessages(
    library(org.Hs.eg.db)
  )

  gene_map[
    ,
    gene_name := AnnotationDbi::mapIds(
      org.Hs.eg.db,
      keys = gene_id,
      column = "SYMBOL",
      keytype = "ENSEMBL",
      multiVals = "first"
    )
  ]
}

gene_map <- gene_map[
  !is.na(gene_name) &
    gene_name != ""
]

gene_map <- unique(
  gene_map,
  by = "gene_name"
)

ann <- merge(
  gene_map,
  ann,
  by = "gene_id",
  all.x = FALSE,
  all.y = TRUE
)

out <- merge(
  genes38[
    ,
    .(
      gene_name,
      IK1_ERG_class,
      IK1_log2FC,
      IK1_padj,
      ERG_log2FC,
      ERG_padj,
      rescue_high_log2FC,
      rescue_high_padj
    )
  ],
  ann,
  by = "gene_name",
  all.x = TRUE
)

for (v in c(
  "ERG_within_2kb",
  "ERG_within_10kb",
  "ERG_within_50kb",
  "ERG_within_100kb"
)) {
  out[is.na(get(v)), (v) := FALSE]
}

out[
  ,
  direction := fifelse(
    IK1_ERG_class == "Concordant down",
    "Shared down",
    "Shared up"
  )
]

summary <- out[
  ,
  .(
    N = .N,
    ERG_2kb_N = sum(ERG_within_2kb),
    ERG_2kb_percent = 100 * mean(ERG_within_2kb),
    ERG_10kb_N = sum(ERG_within_10kb),
    ERG_10kb_percent = 100 * mean(ERG_within_10kb),
    ERG_50kb_N = sum(ERG_within_50kb),
    ERG_50kb_percent = 100 * mean(ERG_within_50kb),
    ERG_100kb_N = sum(ERG_within_100kb),
    ERG_100kb_percent = 100 * mean(ERG_within_100kb)
  ),
  by = direction
]

total <- out[
  ,
  .(
    direction = "All 38",
    N = .N,
    ERG_2kb_N = sum(ERG_within_2kb),
    ERG_2kb_percent = 100 * mean(ERG_within_2kb),
    ERG_10kb_N = sum(ERG_within_10kb),
    ERG_10kb_percent = 100 * mean(ERG_within_10kb),
    ERG_50kb_N = sum(ERG_within_50kb),
    ERG_50kb_percent = 100 * mean(ERG_within_50kb),
    ERG_100kb_N = sum(ERG_within_100kb),
    ERG_100kb_percent = 100 * mean(ERG_within_100kb)
  )
]

summary <- rbind(
  summary,
  total,
  fill = TRUE
)

out[, abs_ERG_log2FC := abs(ERG_log2FC)]

setorder(
  out,
  direction,
  -ERG_within_2kb,
  -ERG_within_10kb,
  -ERG_within_50kb,
  -abs_ERG_log2FC
)

out[, abs_ERG_log2FC := NULL]

fwrite(
  out,
  file.path(
    outdir,
    "Figure7_38_rescued_concordant_genes_ERG_peak_windows.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary,
  file.path(
    outdir,
    "Figure7_38_rescued_concordant_genes_ERG_peak_windows_summary.tsv"
  ),
  sep = "\t"
)

cat("\n===== ERG PEAK WINDOWS IN 38 RESCUED CONCORDANT GENES =====\n")
print(summary)

cat("\n===== GENE-LEVEL RESULTS =====\n")
print(
  out[
    ,
    .(
      gene_name,
      direction,
      IK1_log2FC,
      ERG_log2FC,
      rescue_high_log2FC,
      ERG_within_2kb,
      ERG_within_10kb,
      ERG_within_50kb,
      ERG_within_100kb,
      nearest_min_distance_to_TSS
    )
  ]
)

cat("\nWritten:\n")
cat(
  file.path(
    outdir,
    "Figure7_38_rescued_concordant_genes_ERG_peak_windows.tsv"
  ),
  "\n"
)
