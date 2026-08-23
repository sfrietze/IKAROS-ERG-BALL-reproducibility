#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

## Inputs / outputs

class_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

txdb_file <- "output/figure3/derived/gencode.v36.txdb.sqlite"

outdir <- "output/figure7/final/source_data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(class_file),
  file.exists(txdb_file)
)

## Find replicate ERG narrowPeak files

all_np <- list.files(
  ".",
  pattern = "\\.narrowPeak(\\.bed)?(\\.gz)?$",
  recursive = TRUE,
  full.names = TRUE
)

erg_np <- all_np[
  grepl("ERG", basename(all_np), ignore.case = TRUE)
]

cat("\n===== CANDIDATE ERG NARROWPEAK FILES =====\n")
cat(paste(erg_np, collapse = "\n"), "\n")

## Prefer the naming convention seen in the existing analysis:
## CTRL_ERG_rep1, CTRL_ERG_rep2, IK1_ERG_rep1, IK1_ERG_rep2

pick_one <- function(pattern) {
  z <- erg_np[
    grepl(
      pattern,
      basename(erg_np),
      ignore.case = TRUE
    )
  ]

  if (length(z) != 1L) {
    cat(
      "\nPattern:", pattern,
      "\nMatches:\n",
      paste(z, collapse = "\n"),
      "\n"
    )
    stop(
      "Expected exactly one narrowPeak file for pattern: ",
      pattern
    )
  }

  z
}

con1_file <- pick_one(
  "(CTRL|CON).*ERG.*rep.?1"
)

con2_file <- pick_one(
  "(CTRL|CON).*ERG.*rep.?2"
)

ik1_file <- pick_one(
  "IK1.*ERG.*rep.?1"
)

ik2_file <- pick_one(
  "IK1.*ERG.*rep.?2"
)

files <- data.table(
  sample = c(
    "CON_rep1",
    "CON_rep2",
    "IK1_rep1",
    "IK1_rep2"
  ),
  condition = c(
    "CON",
    "CON",
    "IK1",
    "IK1"
  ),
  file = c(
    con1_file,
    con2_file,
    ik1_file,
    ik2_file
  )
)

cat("\n===== FILES USED =====\n")
print(files)

## Read narrowPeak

read_np <- function(f, sample_name, condition_name) {

  z <- fread(
    f,
    header = FALSE
  )

  if (ncol(z) < 3L) {
    stop("Invalid narrowPeak file: ", f)
  }

  ## narrowPeak/BED is 0-based half-open.
  ## Convert to 1-based closed coordinates for GRanges.
  dt <- data.table(
    chrom = as.character(z[[1]]),
    start = as.integer(z[[2]]) + 1L,
    end = as.integer(z[[3]])
  )

  if (ncol(z) >= 7L) {
    dt[, signalValue := as.numeric(z[[7]])]
  } else {
    dt[, signalValue := NA_real_]
  }

  dt[
    ,
    `:=`(
      sample = sample_name,
      condition = condition_name
    )
  ]

  dt
}

np_list <- Map(
  read_np,
  files$file,
  files$sample,
  files$condition
)

names(np_list) <- files$sample

cat("\n===== RAW PEAK COUNTS =====\n")

print(
  data.table(
    sample = names(np_list),
    N = vapply(
      np_list,
      nrow,
      integer(1)
    )
  )
)

to_gr <- function(dt) {

  gr <- GRanges(
    seqnames = dt$chrom,
    ranges = IRanges(
      start = dt$start,
      end = dt$end
    )
  )

  mcols(gr)$signalValue <- dt$signalValue
  gr
}

gr <- lapply(
  np_list,
  to_gr
)

## Replicate-supported peaks
##
## IMPORTANT:
## We are NOT re-running IDR here.
##
## A supported region is genomic sequence overlapping peaks
## from both replicates of a condition.
##
## CON-supported = overlap CON rep1 & CON rep2
## IK1-supported = overlap IK1 rep1 & IK1 rep2
##
## any >=2/4 = region covered by peaks from >=2 distinct
## replicate peak sets.

pair_supported <- function(a, b) {

  h <- findOverlaps(
    a,
    b,
    ignore.strand = TRUE
  )

  if (length(h) == 0L) {
    return(GRanges())
  }

  p <- pintersect(
    a[queryHits(h)],
    b[subjectHits(h)]
  )

  reduce(p)
}

con_supported <- pair_supported(
  gr$CON_rep1,
  gr$CON_rep2
)

ik1_supported <- pair_supported(
  gr$IK1_rep1,
  gr$IK1_rep2
)

## Any region supported by at least two of four replicate sets.
## We use all six pairwise intersections and then reduce.

sample_pairs <- combn(
  names(gr),
  2,
  simplify = FALSE
)

pair_gr <- lapply(
  sample_pairs,
  function(p) {
    pair_supported(
      gr[[p[1]]],
      gr[[p[2]]]
    )
  }
)

any_supported <- reduce(
  do.call(
    c,
    unname(pair_gr)
  )
)

supported_sets <- list(
  CON_2of2 = con_supported,
  IK1_2of2 = ik1_supported,
  ANY_2of4 = any_supported
)

cat("\n===== REPLICATE-SUPPORTED ERG PEAK COUNTS =====\n")

print(
  data.table(
    ERG_peak_definition = names(supported_sets),
    N_regions = vapply(
      supported_sets,
      length,
      integer(1)
    )
  )
)

## Save BED-like regions for auditability

for (nm in names(supported_sets)) {

  zz <- supported_sets[[nm]]

  fwrite(
    data.table(
      chrom = as.character(seqnames(zz)),
      start_1based = start(zz),
      end_1based = end(zz),
      width = width(zz)
    ),
    file.path(
      outdir,
      paste0(
        "Figure7_ERG_",
        nm,
        "_replicate_supported_regions.tsv"
      )
    ),
    sep = "\t"
  )
}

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

## Gene coordinates

txdb <- AnnotationDbi::loadDb(
  txdb_file
)

gene_gr <- genes(txdb)

gene_ids <- sub(
  "\\..*$",
  "",
  names(gene_gr)
)

mcols(gene_gr)$gene_id <- gene_ids

gene_map <- data.table(
  gene_id = unique(gene_ids)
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

## Annotate ERG peak proximity

windows <- c(
  "2kb" = 2000L,
  "10kb" = 10000L,
  "50kb" = 50000L,
  "100kb" = 100000L
)

annotate_one <- function(peaks, definition, bp, label) {

  gene_window <- promoters(
    gene_gr,
    upstream = bp,
    downstream = bp
  )

  mcols(gene_window)$gene_id <- gene_ids

  h <- findOverlaps(
    gene_window,
    peaks,
    ignore.strand = TRUE
  )

  if (length(h) == 0L) {

    ans <- data.table(
      gene_id = unique(gene_ids)
    )

    ans[
      ,
      value := FALSE
    ]

  } else {

    hit_ids <- unique(
      mcols(gene_window)$gene_id[
        queryHits(h)
      ]
    )

    ans <- data.table(
      gene_id = unique(gene_ids)
    )

    ans[
      ,
      value := gene_id %chin% hit_ids
    ]
  }

  setnames(
    ans,
    "value",
    paste0(
      "ERG_",
      definition,
      "_within_",
      label
    )
  )

  ans
}

ann_list <- list()
k <- 1L

for (definition in names(supported_sets)) {

  for (label in names(windows)) {

    ann_list[[k]] <- annotate_one(
      peaks = supported_sets[[definition]],
      definition = definition,
      bp = windows[[label]],
      label = label
    )

    k <- k + 1L
  }
}

ann <- Reduce(
  function(a, b) {
    merge(
      a,
      b,
      by = "gene_id",
      all = TRUE
    )
  },
  ann_list
)

ann <- merge(
  gene_map,
  ann,
  by = "gene_id"
)

ann <- unique(
  ann,
  by = "gene_name"
)

dat <- merge(
  x,
  ann,
  by = "gene_name",
  all.x = TRUE
)

erg_vars <- grep(
  "^ERG_.*_within_",
  names(dat),
  value = TRUE
)

for (v in erg_vars) {
  dat[
    is.na(get(v)),
    (v) := FALSE
  ]
}

stopifnot(nrow(dat) == 120L)

## Summary + Fisher tests

test_list <- list()
kk <- 1L

for (definition in names(supported_sets)) {

  for (label in names(windows)) {

    var <- paste0(
      "ERG_",
      definition,
      "_within_",
      label
    )

    for (
      dir in c(
        "All concordant",
        "Shared down",
        "Shared up"
      )
    ) {

      dd <- if (dir == "All concordant") {
        dat
      } else {
        dat[direction == dir]
      }

      a <- sum(
        dd$rescued &
          dd[[var]]
      )

      b <- sum(
        dd$rescued &
          !dd[[var]]
      )

      cc <- sum(
        !dd$rescued &
          dd[[var]]
      )

      d <- sum(
        !dd$rescued &
          !dd[[var]]
      )

      mat <- matrix(
        c(
          a, b,
          cc, d
        ),
        nrow = 2,
        byrow = TRUE
      )

      ft <- fisher.test(mat)

      test_list[[kk]] <- data.table(
        ERG_peak_definition = definition,
        direction = dir,
        window = label,

        rescued_N =
          sum(dd$rescued),

        rescued_bound =
          a,

        rescued_bound_percent =
          100 * a /
          sum(dd$rescued),

        not_rescued_N =
          sum(!dd$rescued),

        not_rescued_bound =
          cc,

        not_rescued_bound_percent =
          100 * cc /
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

      kk <- kk + 1L
    }
  }
}

tests <- rbindlist(
  test_list,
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

## Combine with IKAROS annotation from previous analysis

ik_file <- file.path(
  outdir,
  "Figure7_120_concordant_genes_IKAROS_peak_windows.tsv"
)

if (file.exists(ik_file)) {

  ik <- fread(ik_file)

  ik_keep <- c(
    "gene_name",
    grep(
      "^IKAROS_within_",
      names(ik),
      value = TRUE
    )
  )

  ik <- unique(
    ik[
      ,
      ..ik_keep
    ],
    by = "gene_name"
  )

  dat <- merge(
    dat,
    ik,
    by = "gene_name",
    all.x = TRUE
  )
}

## Explicit 50-kb IKAROS x ERG classes

if ("IKAROS_within_50kb" %in% names(dat)) {

  for (
    definition in names(supported_sets)
  ) {

    ergvar <- paste0(
      "ERG_",
      definition,
      "_within_50kb"
    )

    classvar <- paste0(
      "binding_class_",
      definition,
      "_50kb"
    )

    dat[
      ,
      (classvar) := fcase(
        IKAROS_within_50kb &
          get(ergvar),
        "IKAROS+ / ERG+",

        IKAROS_within_50kb &
          !get(ergvar),
        "IKAROS+ / ERG-",

        !IKAROS_within_50kb &
          get(ergvar),
        "IKAROS- / ERG+",

        default =
          "IKAROS- / ERG-"
      )
    ]
  }
}

## Save

fwrite(
  dat,
  file.path(
    outdir,
    "Figure7_120_concordant_genes_replicate_supported_ERG_binding.tsv"
  ),
  sep = "\t"
)

fwrite(
  tests,
  file.path(
    outdir,
    "Figure7_120_concordant_genes_replicate_supported_ERG_binding_Fisher.tsv"
  ),
  sep = "\t"
)

## Print useful results

cat(
  "\n===== PRIMARY: ANY >=2/4 ERG REPLICATES =====\n"
)

print(
  tests[
    ERG_peak_definition == "ANY_2of4",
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
  "\n===== CON 2/2 ERG REPLICATES =====\n"
)

print(
  tests[
    ERG_peak_definition == "CON_2of2",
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
  "\n===== IK1 2/2 ERG REPLICATES =====\n"
)

print(
  tests[
    ERG_peak_definition == "IK1_2of2",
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

if (
  "binding_class_CON_2of2_50kb" %in%
    names(dat)
) {

  cat(
    "\n===== IKAROS x CON-ERG BINDING @ 50 KB =====\n"
  )

  bc <- dat[
    ,
    .(
      N = .N,
      rescued_N = sum(rescued),
      rescue_percent =
        100 * mean(rescued)
    ),
    by = .(
      direction,
      binding_class =
        binding_class_CON_2of2_50kb
    )
  ][
    order(
      direction,
      -rescue_percent
    )
  ]

  print(bc)

  fwrite(
    bc,
    file.path(
      outdir,
      "Figure7_120_IKAROS_CONERG_50kb_binding_classes.tsv"
    ),
    sep = "\t"
  )
}

## ITGA6 sanity check

cat(
  "\n===== ITGA6 SANITY CHECK =====\n"
)

it_cols <- c(
  "gene_name",
  "direction",
  "rescued",
  "IK1_log2FC",
  "ERG_log2FC",
  "rescue_high_log2FC",
  grep(
    "^(IKAROS_within_|ERG_.*_within_)",
    names(dat),
    value = TRUE
  )
)

it_cols <- intersect(
  it_cols,
  names(dat)
)

print(
  dat[
    gene_name == "ITGA6",
    ..it_cols
  ]
)

cat(
  "\nWritten outputs to:",
  outdir,
  "\n"
)
