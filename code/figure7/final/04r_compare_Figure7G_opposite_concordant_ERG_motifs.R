#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Biostrings)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(JASPAR2020)
  library(TFBSTools)
})

qc_file <- "output/figure7/final/source_data/Figure7G_ERG_control_peak_motif_QC.tsv"
out_file <- "output/figure7/final/source_data/Figure7G_Opposite_vs_Concordant_ERG_motif_enrichment.tsv"

x <- fread(qc_file)

x[, motif_group := fifelse(
  grepl("^Opposite", mechanistic_class),
  "Opposite",
  fifelse(
    grepl("^ERG-specific", mechanistic_class),
    "ERG-specific",
    "Concordant"
  )
)]

## Only comparison of interest
x <- x[motif_group %chin% c("Opposite", "Concordant")]

## Build unique regions within each group
make_regions <- function(z) {

  gr <- GRanges(
    seqnames = z$chr,
    ranges = IRanges(
      z$peak_start,
      z$peak_end
    )
  )

  gr <- reduce(gr)

  resize(
    gr,
    width = 500,
    fix = "center"
  )
}

opp <- make_regions(
  unique(x[motif_group == "Opposite",
           .(chr, peak_start, peak_end)])
)

con <- make_regions(
  unique(x[motif_group == "Concordant",
           .(chr, peak_start, peak_end)])
)

## Remove regions appearing in both groups
key <- function(gr)
  paste0(seqnames(gr), ":", start(gr), "-", end(gr))

shared <- intersect(
  key(opp),
  key(con)
)

opp <- opp[!key(opp) %in% shared]
con <- con[!key(con) %in% shared]

canonical <- paste0("chr", c(1:22, "X", "Y"))

opp <- opp[
  as.character(seqnames(opp)) %in% canonical
]

con <- con[
  as.character(seqnames(con)) %in% canonical
]

GENOME <- BSgenome.Hsapiens.UCSC.hg38

opp_seq <- getSeq(
  GENOME,
  trim(opp)
)

con_seq <- getSeq(
  GENOME,
  trim(con)
)

## Remove N-rich sequences
good_seq <- function(s) {
  as.vector(
    letterFrequency(
      s,
      "N",
      as.prob = TRUE
    ) <= 0.10
  )
}

opp_seq <- opp_seq[good_seq(opp_seq)]
con_seq <- con_seq[good_seq(con_seq)]

cat("\n===== DIRECT MOTIF COMPARISON =====\n")
cat("Opposite ERG regions:", length(opp_seq), "\n")
cat("Concordant ERG regions:", length(con_seq), "\n")
cat("Shared regions removed:", length(shared), "\n")

## JASPAR2020 -- same motif collection as Fig. 3E
pfms <- getMatrixSet(
  JASPAR2020,
  opts = list(
    matrixtype = "PFM",
    tax_group = "vertebrates"
  )
)

pwms <- toPWM(pfms)

## Presence/absence of each motif in each 500-bp sequence.
## min.score=85% is intentionally reasonably permissive for
## co-binding motif discovery.
has_motif <- function(seqs, pwm) {

  pwm_mat <- TFBSTools::Matrix(pwm)

  vapply(
    seq_along(seqs),
    function(i) {
      length(
        matchPWM(
          pwm_mat,
          seqs[[i]],
          min.score = "85%"
        )
      ) > 0L
    },
    logical(1)
  )
}

res <- vector(
  "list",
  length(pwms)
)

for (i in seq_along(pwms)) {

  a <- has_motif(
    opp_seq,
    pwms[[i]]
  )

  b <- has_motif(
    con_seq,
    pwms[[i]]
  )

  tab <- matrix(
    c(
      sum(a),
      sum(!a),
      sum(b),
      sum(!b)
    ),
    nrow = 2,
    byrow = TRUE
  )

  ft <- fisher.test(tab)

  res[[i]] <- data.table(
    motif = name(pfms[[i]]),
    JASPAR_ID = ID(pfms[[i]]),

    opposite_with_motif = sum(a),
    opposite_total = length(a),

    concordant_with_motif = sum(b),
    concordant_total = length(b),

    opposite_fraction = mean(a),
    concordant_fraction = mean(b),

    odds_ratio = unname(ft$estimate),
    pvalue = ft$p.value
  )
}

res <- rbindlist(res)

res[
  ,
  padj := p.adjust(
    pvalue,
    method = "BH"
  )
]

res[
  ,
  log2_odds_ratio :=
    log2(odds_ratio)
]

setorder(
  res,
  padj,
  pvalue
)

fwrite(
  res,
  out_file,
  sep = "\t"
)

cat("\n===== TOP OPPOSITE-vs-CONCORDANT MOTIFS =====\n")

print(
  res[
    is.finite(log2_odds_ratio)
  ][
    order(pvalue)
  ][
    1:min(30L, .N),
    .(
      motif,
      opposite_with_motif,
      opposite_total,
      concordant_with_motif,
      concordant_total,
      log2_odds_ratio,
      pvalue,
      padj
    )
  ]
)

cat("\nFDR < 0.05:", sum(res$padj < 0.05, na.rm=TRUE), "\n")
cat("Wrote:", out_file, "\n")
