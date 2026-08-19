#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(SummarizedExperiment)
})

ikaros_file <- "data/supplemental_figure3/derived/ct2_pooled_and_tsne.rds"
erg_con_file <- "data/figure3/motifs/gr_erg_con.rds"
erg_ik1_file <- "data/figure3/motifs/gr_erg_ik1.rds"

out_file <- "output/supplemental_tables/TableS7_ChIP_consensus_peaks.tsv.gz"

files <- c(
  ikaros_file,
  erg_con_file,
  erg_ik1_file
)

missing_files <- files[!file.exists(files)]

if (length(missing_files)) {
  stop(
    "Missing input files:\n",
    paste(missing_files, collapse = "\n")
  )
}

dir.create(
  dirname(out_file),
  recursive = TRUE,
  showWarnings = FALSE
)

ikaros_obj <- readRDS(ikaros_file)
ikaros_all <- rowRanges(ikaros_obj)

required_ikaros_fields <- c(
  "Ikaros_Ctrl_consensus",
  "Ikaros_IK1_consensus",
  "peak_overlap"
)

missing_fields <- setdiff(
  required_ikaros_fields,
  names(mcols(ikaros_all))
)

if (length(missing_fields)) {
  stop(
    "Missing IKAROS metadata fields: ",
    paste(missing_fields, collapse = ", ")
  )
}

make_gr_table <- function(
    gr,
    factor_name,
    condition,
    prefix,
    overlap_class = NULL,
    score = NULL
) {
  n <- length(gr)

  if (is.null(overlap_class)) {
    overlap_class <- rep(NA_character_, n)
  }

  if (is.null(score)) {
    score <- rep(NA_real_, n)
  }

  data.table(
    factor = factor_name,
    condition = condition,
    peak_id = sprintf(
      "%s_%06d",
      prefix,
      seq_len(n)
    ),
    chrom = as.character(seqnames(gr)),
    start = start(gr),
    end = end(gr),
    width = width(gr),
    overlap_class = overlap_class,
    score = as.numeric(score)
  )
}

ikaros_con <- ikaros_all[
  as.logical(
    mcols(ikaros_all)$Ikaros_Ctrl_consensus
  )
]

ikaros_ik1 <- ikaros_all[
  as.logical(
    mcols(ikaros_all)$Ikaros_IK1_consensus
  )
]

ikaros_con_class <- as.character(
  mcols(ikaros_con)$peak_overlap
)

ikaros_ik1_class <- as.character(
  mcols(ikaros_ik1)$peak_overlap
)

ikaros_con_class <- fifelse(
  ikaros_con_class == "Ctrl",
  "CON_only",
  fifelse(
    ikaros_con_class == "Ctrl & IK1",
    "shared",
    ikaros_con_class
  )
)

ikaros_ik1_class <- fifelse(
  ikaros_ik1_class == "IK1",
  "IK1_only",
  fifelse(
    ikaros_ik1_class == "Ctrl & IK1",
    "shared",
    ikaros_ik1_class
  )
)

tab_ikaros_con <- make_gr_table(
  gr = ikaros_con,
  factor_name = "IKAROS",
  condition = "CON",
  prefix = "IKAROS_CON",
  overlap_class = ikaros_con_class
)

tab_ikaros_ik1 <- make_gr_table(
  gr = ikaros_ik1,
  factor_name = "IKAROS",
  condition = "IK1",
  prefix = "IKAROS_IK1",
  overlap_class = ikaros_ik1_class
)

erg_con <- readRDS(erg_con_file)
erg_ik1 <- readRDS(erg_ik1_file)

erg_con_score <- if ("score" %in% names(mcols(erg_con))) {
  mcols(erg_con)$score
} else {
  rep(NA_real_, length(erg_con))
}

erg_ik1_score <- if ("score" %in% names(mcols(erg_ik1))) {
  mcols(erg_ik1)$score
} else {
  rep(NA_real_, length(erg_ik1))
}

erg_hits <- findOverlaps(
  erg_con,
  erg_ik1
)

erg_con_shared <- unique(
  queryHits(erg_hits)
)

erg_ik1_shared <- unique(
  subjectHits(erg_hits)
)

erg_con_class <- rep(
  "CON_only",
  length(erg_con)
)

erg_con_class[
  erg_con_shared
] <- "shared"

erg_ik1_class <- rep(
  "IK1_only",
  length(erg_ik1)
)

erg_ik1_class[
  erg_ik1_shared
] <- "shared"

tab_erg_con <- make_gr_table(
  gr = erg_con,
  factor_name = "ERG",
  condition = "CON",
  prefix = "ERG_CON",
  overlap_class = erg_con_class,
  score = erg_con_score
)

tab_erg_ik1 <- make_gr_table(
  gr = erg_ik1,
  factor_name = "ERG",
  condition = "IK1",
  prefix = "ERG_IK1",
  overlap_class = erg_ik1_class,
  score = erg_ik1_score
)

table_s7 <- rbindlist(
  list(
    tab_ikaros_con,
    tab_ikaros_ik1,
    tab_erg_con,
    tab_erg_ik1
  ),
  use.names = TRUE
)

setorder(
  table_s7,
  factor,
  condition,
  chrom,
  start,
  end
)

fwrite(
  table_s7,
  out_file,
  sep = "\t",
  na = "NA"
)

cat(
  "Consensus peaks:\n"
)

print(
  table_s7[
    ,
    .N,
    by = .(
      factor,
      condition,
      overlap_class
    )
  ][
    order(
      factor,
      condition,
      overlap_class
    )
  ]
)

cat(
  "\nCondition totals:\n"
)

print(
  table_s7[
    ,
    .N,
    by = .(
      factor,
      condition
    )
  ]
)

cat(
  "\nWrote:",
  out_file,
  "\n"
)
