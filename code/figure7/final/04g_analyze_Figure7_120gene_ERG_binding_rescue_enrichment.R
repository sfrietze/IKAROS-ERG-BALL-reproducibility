#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

## Files

class_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

chip_file <- "output/supplemental_tables/TableS7_ChIP_consensus_peaks.tsv.gz"
txdb_file <- "output/figure3/derived/gencode.v36.txdb.sqlite"

outdir <- "output/figure7/final/source_data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(class_file),
  file.exists(chip_file),
  file.exists(txdb_file)
)

## 120 concordant IK1 / ERG genes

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

## Same high-dose rescue definition used previously.
## Expected rescue = significant high-dose response in the
## direction opposite ERG CRISPRi / IK1 perturbation.

x[
  ,
  rescued := rescue_high_expected == TRUE
]

cat("\n===== 120 CONCORDANT GENES =====\n")

print(
  x[
    ,
    .N,
    by = .(direction, rescued)
  ]
)

## Expected:
## Shared down TRUE   23
## Shared down FALSE  62
## Shared up   TRUE   15
## Shared up   FALSE  20

## ERG ChIP peaks

chip <- fread(chip_file)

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

## Gene annotation

txdb <- AnnotationDbi::loadDb(txdb_file)

gene_gr <- genes(txdb)

gene_ids <- sub(
  "\\..*$",
  "",
  names(gene_gr)
)

mcols(gene_gr)$gene_id_clean <- gene_ids

## map ENSEMBL -> symbol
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

## Function: ERG peaks within +/- TSS window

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

      shared =
        any(peak_state == "shared"),

      CON_specific =
        any(peak_state == "CON_specific"),

      IK1_specific =
        any(peak_state == "IK1_specific")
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
        "ERG_peak_count_",
        "ERG_shared_",
        "ERG_CON_specific_",
        "ERG_IK1_specific_"
      ),
      label
    )
  )

  ans
}

## Generate windows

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

## fill missing counts
for (
  v in grep(
    "^ERG_peak_count_",
    names(ann),
    value = TRUE
  )
) {
  ann[
    is.na(get(v)),
    (v) := 0L
  ]
}

## fill missing logicals
for (
  v in grep(
    "^ERG_(shared|CON_specific|IK1_specific)_",
    names(ann),
    value = TRUE
  )
) {
  ann[
    is.na(get(v)),
    (v) := FALSE
  ]
}

## add gene symbols
ann <- merge(
  gene_map,
  ann,
  by = "gene_id",
  all.y = TRUE
)

## Merge onto 120-gene set

keep_cols <- c(
  "gene_name",
  "gene_id",
  grep(
    "^ERG_",
    names(ann),
    value = TRUE
  )
)

ann2 <- ann[
  ,
  ..keep_cols
]

## One row per gene symbol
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

## Genes with no overlapping peak need explicit zero/FALSE
for (
  v in grep(
    "^ERG_peak_count_",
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
    "^ERG_(shared|CON_specific|IK1_specific)_",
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
    ERG_within_2kb =
      ERG_peak_count_2kb > 0,

    ERG_within_10kb =
      ERG_peak_count_10kb > 0,

    ERG_within_50kb =
      ERG_peak_count_50kb > 0,

    ERG_within_100kb =
      ERG_peak_count_100kb > 0
  )
]

stopifnot(nrow(dat) == 120L)

## Descriptive summary

summary <- dat[
  ,
  .(
    N = .N,

    ERG_2kb_N =
      sum(ERG_within_2kb),

    ERG_2kb_percent =
      100 * mean(ERG_within_2kb),

    ERG_10kb_N =
      sum(ERG_within_10kb),

    ERG_10kb_percent =
      100 * mean(ERG_within_10kb),

    ERG_50kb_N =
      sum(ERG_within_50kb),

    ERG_50kb_percent =
      100 * mean(ERG_within_50kb),

    ERG_100kb_N =
      sum(ERG_within_100kb),

    ERG_100kb_percent =
      100 * mean(ERG_within_100kb)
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

## Fisher tests

windows <- c(
  "2kb",
  "10kb",
  "50kb",
  "100kb"
)

fisher_list <- list()

k <- 1L

for (
  dir in c(
    "Shared down",
    "Shared up"
  )
) {

  dd <- dat[
    direction == dir
  ]

  for (win in windows) {

    var <- paste0(
      "ERG_within_",
      win
    )

    tab <- table(
      dd$rescued,
      dd[[var]]
    )

    ## Force full 2x2 table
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

    fisher_list[[k]] <- data.table(
      direction = dir,
      window = win,

      rescued_N =
        sum(dd$rescued),

      not_rescued_N =
        sum(!dd$rescued),

      rescued_bound =
        a,

      rescued_unbound =
        b,

      not_rescued_bound =
        c,

      not_rescued_unbound =
        d,

      rescued_bound_percent =
        100 * a /
        sum(dd$rescued),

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

fisher_dt <- rbindlist(
  fisher_list,
  fill = TRUE
)

fisher_dt[
  ,
  fisher_FDR :=
    p.adjust(
      fisher_p,
      method = "BH"
    )
]

## Also test all 120 together

overall_list <- list()

for (i in seq_along(windows)) {

  win <- windows[i]

  var <- paste0(
    "ERG_within_",
    win
  )

  a <- sum(
    dat$rescued &
    dat[[var]]
  )

  b <- sum(
    dat$rescued &
    !dat[[var]]
  )

  c <- sum(
    !dat$rescued &
    dat[[var]]
  )

  d <- sum(
    !dat$rescued &
    !dat[[var]]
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

  overall_list[[i]] <- data.table(
    direction = "All concordant",
    window = win,

    rescued_N =
      sum(dat$rescued),

    not_rescued_N =
      sum(!dat$rescued),

    rescued_bound =
      a,

    rescued_unbound =
      b,

    not_rescued_bound =
      c,

    not_rescued_unbound =
      d,

    rescued_bound_percent =
      100 * a /
      sum(dat$rescued),

    not_rescued_bound_percent =
      100 * c /
      sum(!dat$rescued),

    odds_ratio =
      unname(ft$estimate),

    conf_low =
      ft$conf.int[1],

    conf_high =
      ft$conf.int[2],

    fisher_p =
      ft$p.value
  )
}

overall_dt <- rbindlist(
  overall_list
)

overall_dt[
  ,
  fisher_FDR :=
    p.adjust(
      fisher_p,
      method = "BH"
    )
]

tests <- rbind(
  fisher_dt,
  overall_dt,
  fill = TRUE
)

## Write

fwrite(
  dat,
  file.path(
    outdir,
    "Figure7_120_concordant_genes_ERG_peak_windows.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary,
  file.path(
    outdir,
    "Figure7_120_concordant_genes_ERG_peak_windows_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  tests,
  file.path(
    outdir,
    "Figure7_120_concordant_genes_ERG_binding_rescue_Fisher.tsv"
  ),
  sep = "\t"
)

## Print

cat(
  "\n===== ERG BINDING: RESCUED VS NOT RESCUED =====\n"
)

print(summary)

cat(
  "\n===== FISHER TESTS =====\n"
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
  "\n===== MOST PROXIMAL ERG-BOUND GENES =====\n"
)

print(
  dat[
    ERG_within_100kb == TRUE,
    .(
      gene_name,
      direction,
      rescued,
      IK1_log2FC,
      ERG_log2FC,
      rescue_high_log2FC,
      ERG_within_2kb,
      ERG_within_10kb,
      ERG_within_50kb,
      ERG_within_100kb
    )
  ][
    order(
      direction,
      -rescued,
      -ERG_within_2kb,
      -ERG_within_10kb,
      -ERG_within_50kb
    )
  ]
)

cat(
  "\nWritten outputs to:",
  outdir,
  "\n"
)
