#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Biostrings)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(monaLisa)
  library(JASPAR2020)
  library(TFBSTools)
  library(SummarizedExperiment)
  library(BiocParallel)
})

qc_file <- "output/figure7/final/source_data/Figure7G_ERG_control_peak_motif_QC.tsv"
outdir <- "output/figure7/final/source_data"

stopifnot(file.exists(qc_file))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

x <- fread(qc_file)

## Collapse six mechanistic classes into three biological groups
x[
  ,
  motif_group := fifelse(
    grepl("^Opposite", mechanistic_class),
    "Opposite",
    fifelse(
      grepl("^ERG-specific", mechanistic_class),
      "ERG-specific",
      "Concordant"
    )
  )
]

## ------------------------------------------------------------
## Collapse overlapping rep1/rep2 ERG peaks within each group.
## This prevents the same control ERG locus being counted twice.
## ------------------------------------------------------------

make_group_gr <- function(z) {

  gr <- GRanges(
    seqnames = z$chr,
    ranges = IRanges(
      start = z$peak_start,
      end = z$peak_end
    )
  )

  gr <- reduce(gr)

  ## Match Figure 3E: 500 bp centered on ERG region
  resize(
    gr,
    width = 500,
    fix = "center"
  )
}

group_order <- c(
  "Concordant",
  "Opposite",
  "ERG-specific"
)

peak_sets <- lapply(
  group_order,
  function(g) {
    make_group_gr(
      unique(
        x[
          motif_group == g,
          .(chr, peak_start, peak_end)
        ]
      )
    )
  }
)

names(peak_sets) <- group_order

cat("\n===== UNIQUE CONTROL ERG REGIONS =====\n")

qc <- data.table(
  motif_group = group_order,
  n_regions = vapply(
    peak_sets,
    length,
    integer(1)
  )
)

print(qc)

## ------------------------------------------------------------
## IMPORTANT:
## A genomic ERG peak can lie within 100 kb of genes belonging
## to different expression groups. Remove such ambiguous peaks
## rather than count the same sequence in multiple bins.
## ------------------------------------------------------------

region_keys <- lapply(
  peak_sets,
  function(gr) {
    paste0(
      seqnames(gr), ":",
      start(gr), "-",
      end(gr)
    )
  }
)

all_keys <- unlist(region_keys, use.names = FALSE)
ambiguous <- unique(
  all_keys[duplicated(all_keys) | duplicated(all_keys, fromLast = TRUE)]
)

if (length(ambiguous)) {
  for (g in names(peak_sets)) {
    key <- region_keys[[g]]
    peak_sets[[g]] <- peak_sets[[g]][!key %in% ambiguous]
  }
}

cat("\nAmbiguous regions removed:", length(ambiguous), "\n")

qc_filtered <- data.table(
  motif_group = group_order,
  n_regions_after_ambiguity_filter = vapply(
    peak_sets,
    length,
    integer(1)
  )
)

print(qc_filtered)

## Canonical chromosomes only
canonical <- paste0(
  "chr",
  c(1:22, "X", "Y")
)

peak_sets <- lapply(
  peak_sets,
  function(gr) {
    gr[
      as.character(seqnames(gr)) %in% canonical
    ]
  }
)

## ------------------------------------------------------------
## Sequence extraction -- same strategy as Figure 3E
## ------------------------------------------------------------

GENOME <- BSgenome.Hsapiens.UCSC.hg38

seq_list <- lapply(
  peak_sets,
  function(gr) {
    getSeq(
      GENOME,
      trim(gr)
    )
  }
)

seqs <- do.call(
  c,
  unname(seq_list)
)

bins <- factor(
  rep(
    names(seq_list),
    lengths(seq_list)
  ),
  levels = group_order
)

## Remove empty / N-rich sequences
keep <- width(seqs) > 0
seqs <- seqs[keep]
bins <- bins[keep]

n_frac <- Biostrings::letterFrequency(
  seqs,
  "N",
  as.prob = TRUE
)

keep <- as.vector(n_frac <= 0.10)

seqs <- seqs[keep]
bins <- droplevels(bins[keep])

names(seqs) <- paste0(
  as.character(bins),
  "_",
  seq_along(seqs)
)

cat("\n===== SEQUENCES USED =====\n")
print(table(bins))

## ------------------------------------------------------------
## JASPAR2020 vertebrate motifs -- same as Figure 3E
## ------------------------------------------------------------

pfms <- getMatrixSet(
  JASPAR2020,
  opts = list(
    matrixtype = "PFM",
    tax_group = "vertebrates"
  )
)

pwms <- toPWM(pfms)

set.seed(1)

se <- calcBinnedMotifEnrR(
  seqs = seqs,
  bins = bins,
  pwmL = pwms,
  BPPARAM = BiocParallel::SerialParam()
)

saveRDS(
  se,
  file.path(
    outdir,
    "Figure7G_ERG_peak_motif_enrichment.rds"
  )
)

## ------------------------------------------------------------
## Export complete motif enrichment table
## ------------------------------------------------------------

motif_names <- rowData(se)$motif.name
log2enr <- assay(se, "log2enr")
neglog10padj <- assay(se, "negLog10Padj")

res <- rbindlist(
  lapply(
    seq_len(ncol(se)),
    function(j) {
      data.table(
        motif = motif_names,
        motif_group = colnames(se)[j],
        log2_enrichment = log2enr[, j],
        negLog10_padj = neglog10padj[, j],
        padj = 10^(-neglog10padj[, j])
      )
    }
  )
)

setorder(
  res,
  motif_group,
  -negLog10_padj
)

fwrite(
  res,
  file.path(
    outdir,
    "Figure7G_ERG_peak_motif_enrichment.tsv"
  ),
  sep = "\t"
)

fwrite(
  merge(
    qc,
    qc_filtered,
    by = "motif_group"
  ),
  file.path(
    outdir,
    "Figure7G_ERG_peak_motif_region_counts.tsv"
  ),
  sep = "\t"
)

cat("\n===== TOP MOTIFS PER GROUP =====\n")

print(
  res[
    ,
    head(.SD, 10),
    by = motif_group
  ][
    ,
    .(
      motif_group,
      motif,
      log2_enrichment,
      padj
    )
  ]
)

cat("\nMotif analysis complete.\n")
