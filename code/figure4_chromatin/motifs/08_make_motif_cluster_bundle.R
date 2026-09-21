#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
  library(monaLisa)
  library(JASPAR2020)
  library(TFBSTools)
  library(SummarizedExperiment)
  library(Biostrings)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(BiocParallel)
  library(dplyr)
})

GENOME <- BSgenome.Hsapiens.UCSC.hg38

region_files <- c(
  IKAROS_CON_only = "data/figure4_chromatin/motifs/regions/IKAROS_CON_only.bed",
  IKAROS_IK1_only = "data/figure4_chromatin/motifs/regions/IKAROS_IK1_only.bed",
  IKAROS_shared = "data/figure4_chromatin/motifs/regions/IKAROS_shared.bed",
  ERG_CON_only = "data/figure4_chromatin/motifs/regions/ERG_CON_only.bed",
  ERG_IK1_only = "data/figure4_chromatin/motifs/regions/ERG_IK1_only.bed",
  ERG_shared = "data/figure4_chromatin/motifs/regions/ERG_shared.bed"
)

out_file <- "output/figure4_chromatin/motifs/Figure4E_motif_cluster_bundle.rds"
summary_file <- "output/figure4_chromatin/motifs/Figure4E_motif_cluster_summary.tsv"

missing_files <- region_files[!file.exists(region_files)]

if (length(missing_files)) {
  stop(
    "Missing region files:\n",
    paste(missing_files, collapse = "\n")
  )
}

dir.create(
  dirname(out_file),
  recursive = TRUE,
  showWarnings = FALSE
)

peak_sets <- lapply(
  region_files,
  rtracklayer::import
)

peak_sets <- lapply(
  peak_sets,
  function(gr) {
    gr <- gr[
      as.character(seqnames(gr)) %in%
        paste0("chr", c(1:22, "X", "Y"))
    ]

    gr
  }
)

group_counts_before_sequence_filtering <- vapply(
  peak_sets,
  length,
  integer(1)
)

peak_sets_tight <- lapply(
  peak_sets,
  function(gr) {
    resize(
      gr,
      width = 500,
      fix = "center"
    )
  }
)

seq_list <- lapply(
  peak_sets_tight,
  function(gr) {
    getSeq(
      GENOME,
      trim(gr)
    )
  }
)

group_names <- names(seq_list)

seqs <- do.call(
  c,
  unname(seq_list)
)

bins <- factor(
  rep(
    group_names,
    lengths(seq_list)
  ),
  levels = group_names
)

keep <- width(seqs) > 0

seqs <- seqs[keep]
bins <- droplevels(
  bins[keep]
)

n_frac <- Biostrings::letterFrequency(
  seqs,
  "N",
  as.prob = TRUE
)

keep <- as.vector(
  n_frac <= 0.10
)

seqs <- seqs[keep]
bins <- droplevels(
  bins[keep]
)

names(seqs) <- paste0(
  as.character(bins),
  "_",
  seq_along(seqs)
)

group_counts_after_sequence_filtering <- table(
  factor(
    bins,
    levels = group_names
  )
)

pfms <- getMatrixSet(
  JASPAR2020,
  opts = list(
    matrixtype = "PFM",
    tax_group = "vertebrates"
  )
)

pwms <- toPWM(
  pfms
)

se_all <- calcBinnedMotifEnrR(
  seqs = seqs,
  bins = bins,
  pwmL = pwms,
  BPPARAM = BiocParallel::SerialParam()
)

motif_family <- function(x) {
  x <- toupper(x)

  dplyr::case_when(
    grepl("\\b(ERG|ETS|ELK|ETV|SPI1|FLI1|FEV)\\b", x) ~ "ETS",
    grepl("\\b(IKZF|IKAROS)\\b", x) ~ "IKZF",
    grepl("\\bIRF\\d*\\b", x) ~ "IRF",
    grepl("\\bSTAT\\d*\\b", x) ~ "STAT",
    grepl("\\bRUNX|CBFA\\b", x) ~ "RUNX",
    grepl("\\bCEBP\\b", x) ~ "CEBP",
    grepl("\\bNF.?KB|RELA|NFKB\\b", x) ~ "NFkB",
    grepl("\\b(AP-?1|FOS|JUN)\\b", x) ~ "AP1",
    grepl("\\bKLF|SP\\d+\\b", x) ~ "KLF/SP",
    TRUE ~ "other"
  )
}

rowData(se_all)$family <- motif_family(
  rowData(se_all)$motif.name
)

best_per_family_matrix <- function(se) {
  fam <- rowData(se)$family
  mname <- rowData(se)$motif.name
  groups <- colnames(se)

  fdr <- assay(
    se,
    "negLog10Padj"
  )

  l2 <- assay(
    se,
    "log2enr"
  )

  fam_levels <- sort(
    unique(fam)
  )

  mat <- matrix(
    NA_real_,
    nrow = length(fam_levels),
    ncol = length(groups),
    dimnames = list(
      fam_levels,
      groups
    )
  )

  lab <- matrix(
    NA_character_,
    nrow = length(fam_levels),
    ncol = length(groups),
    dimnames = list(
      fam_levels,
      groups
    )
  )

  for (fi in seq_along(fam_levels)) {
    idx <- which(
      fam == fam_levels[fi]
    )

    if (!length(idx)) {
      next
    }

    for (g in seq_along(groups)) {
      j <- idx[
        which.max(
          fdr[idx, g]
        )
      ]

      mat[fi, g] <- l2[j, g]
      lab[fi, g] <- mname[j]
    }
  }

  list(
    values = mat,
    labels = lab
  )
}

bp <- best_per_family_matrix(
  se_all
)

motif_names <- sort(
  unique(
    as.vector(
      bp$labels[
        !is.na(bp$labels)
      ]
    )
  )
)

pfm_all <- rowData(se_all)$motif.pfm
nm_all <- rowData(se_all)$motif.name

idx <- match(
  motif_names,
  nm_all
)

if (anyNA(idx)) {
  stop(
    "Selected motifs could not be matched to JASPAR PFMs."
  )
}

pfm_sel <- pfm_all[
  idx
]

se_sel <- se_all[
  idx,
  ,
  drop = FALSE
]

stopifnot(
  identical(
    unname(
      rowData(se_sel)$motif.name
    ),
    unname(
      motif_names
    )
  )
)

expected_groups <- c(
  "IKAROS_CON_only",
  "IKAROS_IK1_only",
  "IKAROS_shared",
  "ERG_CON_only",
  "ERG_IK1_only",
  "ERG_shared"
)

stopifnot(
  identical(
    colnames(se_sel),
    expected_groups
  )
)

bundle <- list(
  pfm_sel = pfm_sel,
  se_sel = se_sel,
  motif_names = motif_names,
  groups = colnames(se_sel)
)

saveRDS(
  bundle,
  out_file
)

summary_dt <- data.frame(
  group = expected_groups,
  region_file = unname(
    region_files[
      expected_groups
    ]
  ),
  regions_before_sequence_filtering =
    as.integer(
      group_counts_before_sequence_filtering[
        expected_groups
      ]
    ),
  sequences_used_for_motif_analysis =
    as.integer(
      group_counts_after_sequence_filtering[
        expected_groups
      ]
    )
)

write.table(
  summary_dt,
  summary_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(
  summary_dt,
  row.names = FALSE
)

cat(
  "Motifs selected:",
  length(motif_names),
  "\n"
)

cat(
  "Bundle dimensions:",
  nrow(se_sel),
  "x",
  ncol(se_sel),
  "\n"
)

cat(
  "Groups:",
  paste(
    colnames(se_sel),
    collapse = ", "
  ),
  "\n"
)

cat(
  "Wrote:",
  out_file,
  "\n"
)
