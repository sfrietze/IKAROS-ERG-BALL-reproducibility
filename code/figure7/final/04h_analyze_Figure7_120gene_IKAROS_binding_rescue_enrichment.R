#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

class_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

chip_file <- "output/supplemental_tables/TableS7_ChIP_consensus_peaks.tsv.gz"
txdb_file <- "output/figure3/derived/gencode.v36.txdb.sqlite"

outdir <- "output/figure7/final/source_data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

x <- fread(class_file)

x <- x[
  IK1_ERG_class %chin% c(
    "Concordant down",
    "Concordant up"
  )
]

stopifnot(nrow(x) == 120L)

x[
  ,
  direction := fifelse(
    IK1_ERG_class == "Concordant down",
    "Shared down",
    "Shared up"
  )
]

x[
  ,
  rescued := rescue_high_expected == TRUE
]

cat("\n===== 120 CONCORDANT GENES =====\n")
print(
  x[
    ,
    .N,
    by = .(
      direction,
      rescued
    )
  ]
)

chip <- fread(chip_file)

cat("\n===== AVAILABLE CHIP FACTORS =====\n")
print(
  chip[
    ,
    .N,
    by = factor
  ][order(-N)]
)

ikaros_names <- c(
  "IKAROS",
  "IKZF1",
  "IK1"
)

chip_ik <- chip[
  toupper(factor) %chin% ikaros_names
]

if (nrow(chip_ik) == 0L) {
  stop(
    paste0(
      "No IKAROS/IKZF1/IK1 peaks found in ",
      chip_file,
      ". Check printed factor names."
    )
  )
}

cat("\nIKAROS peaks used:", nrow(chip_ik), "\n")

chip_ik[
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

peaks <- GRanges(
  seqnames = chip_ik$chrom,
  ranges = IRanges(
    start = chip_ik$start,
    end = chip_ik$end
  )
)

mcols(peaks)$peak_id <- chip_ik$peak_id
mcols(peaks)$peak_state <- chip_ik$peak_state
mcols(peaks)$condition <- chip_ik$condition

txdb <- AnnotationDbi::loadDb(txdb_file)

gene_gr <- genes(txdb)

gene_ids <- sub(
  "\\..*$",
  "",
  names(gene_gr)
)

mcols(gene_gr)$gene_id_clean <- gene_ids

gene_map <- data.table(
  gene_id = gene_ids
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

gene_map <- gene_map[
  !is.na(gene_name) &
    gene_name != ""
]

gene_map <- unique(
  gene_map,
  by = "gene_name"
)

make_window <- function(bp, label) {

  gr <- promoters(
    gene_gr,
    upstream = bp,
    downstream = bp
  )

  mcols(gr)$gene_id_clean <- gene_ids

  h <- findOverlaps(
    peaks,
    gr,
    ignore.strand = TRUE
  )

  if (length(h) == 0L) {
    return(
      data.table(
        gene_id = character()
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
      peak_id =
        mcols(peaks)$peak_id[peak_index],

      peak_state =
        mcols(peaks)$peak_state[peak_index],

      gene_id =
        mcols(gr)$gene_id_clean[gene_index]
    )
  ]

  ans <- dt[
    ,
    .(
      peak_count = uniqueN(peak_id),
      shared = any(
        peak_state == "shared",
        na.rm = TRUE
      ),
      CON_specific = any(
        peak_state == "CON_specific",
        na.rm = TRUE
      ),
      IK1_specific = any(
        peak_state == "IK1_specific",
        na.rm = TRUE
      )
    ),
    by = gene_id
  ]

  setnames(
    ans,
    c(
      "peak_count",
      "shared",
      "CON_specific",
      "IK1_specific"
    ),
    paste0(
      c(
        "IKAROS_peak_count_",
        "IKAROS_shared_",
        "IKAROS_CON_specific_",
        "IKAROS_IK1_specific_"
      ),
      label
    )
  )

  ans
}

w2   <- make_window(2000,   "2kb")
w10  <- make_window(10000,  "10kb")
w50  <- make_window(50000,  "50kb")
w100 <- make_window(100000, "100kb")

ann <- Reduce(
  function(a, b) {
    merge(
      a,
      b,
      by = "gene_id",
      all = TRUE
    )
  },
  list(
    w2,
    w10,
    w50,
    w100
  )
)

for (
  v in grep(
    "^IKAROS_peak_count_",
    names(ann),
    value = TRUE
  )
) {
  ann[
    is.na(get(v)),
    (v) := 0L
  ]
}

for (
  v in grep(
    "^IKAROS_(shared|CON_specific|IK1_specific)_",
    names(ann),
    value = TRUE
  )
) {
  ann[
    is.na(get(v)),
    (v) := FALSE
  ]
}

ann <- merge(
  gene_map,
  ann,
  by = "gene_id",
  all.y = TRUE
)

keep_cols <- c(
  "gene_name",
  "gene_id",
  grep(
    "^IKAROS_",
    names(ann),
    value = TRUE
  )
)

ann2 <- ann[
  ,
  ..keep_cols
]

ann2 <- unique(
  ann2,
  by = "gene_name"
)

dat <- merge(
  x,
  ann2,
  by = "gene_name",
  all.x = TRUE
)

for (
  v in grep(
    "^IKAROS_peak_count_",
    names(dat),
    value = TRUE
  )
) {
  dat[
    is.na(get(v)),
    (v) := 0L
  ]
}

for (
  v in grep(
    "^IKAROS_(shared|CON_specific|IK1_specific)_",
    names(dat),
    value = TRUE
  )
) {
  dat[
    is.na(get(v)),
    (v) := FALSE
  ]
}

dat[
  ,
  `:=`(
    IKAROS_within_2kb =
      IKAROS_peak_count_2kb > 0,

    IKAROS_within_10kb =
      IKAROS_peak_count_10kb > 0,

    IKAROS_within_50kb =
      IKAROS_peak_count_50kb > 0,

    IKAROS_within_100kb =
      IKAROS_peak_count_100kb > 0
  )
]

stopifnot(nrow(dat) == 120L)

summary <- dat[
  ,
  .(
    N = .N,

    IKAROS_2kb_N =
      sum(IKAROS_within_2kb),

    IKAROS_2kb_percent =
      100 * mean(IKAROS_within_2kb),

    IKAROS_10kb_N =
      sum(IKAROS_within_10kb),

    IKAROS_10kb_percent =
      100 * mean(IKAROS_within_10kb),

    IKAROS_50kb_N =
      sum(IKAROS_within_50kb),

    IKAROS_50kb_percent =
      100 * mean(IKAROS_within_50kb),

    IKAROS_100kb_N =
      sum(IKAROS_within_100kb),

    IKAROS_100kb_percent =
      100 * mean(IKAROS_within_100kb)
  ),
  by = .(
    direction,
    rescue_status = fifelse(
      rescued,
      "Rescued",
      "Not rescued"
    )
  )
]

windows <- c(
  "2kb",
  "10kb",
  "50kb",
  "100kb"
)

tests <- list()
k <- 1L

for (
  dir in c(
    "Shared down",
    "Shared up",
    "All concordant"
  )
) {

  dd <- if (dir == "All concordant") {
    dat
  } else {
    dat[direction == dir]
  }

  for (win in windows) {

    var <- paste0(
      "IKAROS_within_",
      win
    )

    a <- sum(
      dd$rescued &
        dd[[var]]
    )

    b <- sum(
      dd$rescued &
        !dd[[var]]
    )

    c <- sum(
      !dd$rescued &
        dd[[var]]
    )

    d <- sum(
      !dd$rescued &
        !dd[[var]]
    )

    m <- matrix(
      c(
        a, b,
        c, d
      ),
      nrow = 2,
      byrow = TRUE
    )

    ft <- fisher.test(m)

    tests[[k]] <- data.table(
      direction = dir,
      window = win,

      rescued_N =
        sum(dd$rescued),

      not_rescued_N =
        sum(!dd$rescued),

      rescued_bound =
        a,

      rescued_bound_percent =
        100 * a /
        sum(dd$rescued),

      not_rescued_bound =
        c,

      not_rescued_bound_percent =
        100 * c /
        sum(!dd$rescued),

      odds_ratio =
        unname(ft$estimate),

      conf_low =
        ft$conf.int[1],

      conf_high =
        ft$conf.int[2],

      fisher_p =
        ft$p.value
    )

    k <- k + 1L
  }
}

tests <- rbindlist(
  tests,
  fill = TRUE
)

tests[
  ,
  fisher_FDR :=
    p.adjust(
      fisher_p,
      method = "BH"
    )
]

fwrite(
  dat,
  file.path(
    outdir,
    "Figure7_120_concordant_genes_IKAROS_peak_windows.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary,
  file.path(
    outdir,
    "Figure7_120_concordant_genes_IKAROS_peak_windows_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  tests,
  file.path(
    outdir,
    "Figure7_120_concordant_genes_IKAROS_binding_rescue_Fisher.tsv"
  ),
  sep = "\t"
)

cat(
  "\n===== IKAROS BINDING: RESCUED VS NOT RESCUED =====\n"
)

print(summary)

cat(
  "\n===== IKAROS FISHER TESTS =====\n"
)

print(
  tests[
    ,
    .(
      direction,
      window,
      rescued_bound,
      rescued_N,
      rescued_bound_percent,
      not_rescued_bound,
      not_rescued_N,
      not_rescued_bound_percent,
      odds_ratio,
      fisher_p,
      fisher_FDR
    )
  ]
)

cat(
  "\n===== IKAROS-BOUND RESCUED GENES =====\n"
)

print(
  dat[
    rescued == TRUE &
      IKAROS_within_100kb == TRUE,
    .(
      gene_name,
      direction,
      IK1_log2FC,
      ERG_log2FC,
      rescue_high_log2FC,
      IKAROS_within_2kb,
      IKAROS_within_10kb,
      IKAROS_within_50kb,
      IKAROS_within_100kb
    )
  ][
    order(
      direction,
      -IKAROS_within_2kb,
      -IKAROS_within_10kb,
      -IKAROS_within_50kb
    )
  ]
)
