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
out_file <- "output/figure7/final/source_data/Figure7G_Opposite_vs_Concordant_ERG_motif_family_enrichment.tsv"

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

x <- x[motif_group %chin% c("Opposite", "Concordant")]

make_regions <- function(z) {
  gr <- GRanges(
    seqnames = z$chr,
    ranges = IRanges(z$peak_start, z$peak_end)
  )
  gr <- reduce(gr)
  resize(gr, width = 500, fix = "center")
}

opp <- make_regions(
  unique(x[motif_group == "Opposite", .(chr, peak_start, peak_end)])
)

con <- make_regions(
  unique(x[motif_group == "Concordant", .(chr, peak_start, peak_end)])
)

key <- function(gr) {
  paste0(seqnames(gr), ":", start(gr), "-", end(gr))
}

shared <- intersect(key(opp), key(con))

opp <- opp[!key(opp) %in% shared]
con <- con[!key(con) %in% shared]

canonical <- paste0("chr", c(1:22, "X", "Y"))

opp <- opp[as.character(seqnames(opp)) %in% canonical]
con <- con[as.character(seqnames(con)) %in% canonical]

GENOME <- BSgenome.Hsapiens.UCSC.hg38

opp_seq <- getSeq(GENOME, trim(opp))
con_seq <- getSeq(GENOME, trim(con))

good_seq <- function(s) {
  as.vector(
    letterFrequency(s, "N", as.prob = TRUE) <= 0.10
  )
}

opp_seq <- opp_seq[good_seq(opp_seq)]
con_seq <- con_seq[good_seq(con_seq)]

cat("\n===== REGIONS =====\n")
cat("Opposite:", length(opp_seq), "\n")
cat("Concordant:", length(con_seq), "\n")

motif_family <- function(x) {
  x <- toupper(x)

  fifelse(
    grepl("\\b(ERG|ETS|ELK|ETV|SPI1|FLI1|FEV)\\b", x), "ETS",
  fifelse(
    grepl("\\b(IKZF|IKAROS)\\b", x), "IKZF",
  fifelse(
    grepl("\\bIRF[0-9]*\\b", x), "IRF",
  fifelse(
    grepl("\\bSTAT[0-9]*\\b", x), "STAT",
  fifelse(
    grepl("\\bRUNX|CBFA\\b", x), "RUNX",
  fifelse(
    grepl("\\bCEBP\\b", x), "CEBP",
  fifelse(
    grepl("\\bNF.?KB|RELA|NFKB|\\bREL\\b", x), "NFkB",
  fifelse(
    grepl("\\b(AP-?1|FOS|JUN)\\b", x), "AP1",
  fifelse(
    grepl("\\bKLF|SP[0-9]+\\b", x), "KLF/SP",
    NA_character_
  )))))))))
}

families <- c(
  "ETS", "IKZF", "IRF", "STAT", "RUNX",
  "CEBP", "NFkB", "AP1", "KLF/SP"
)

pfms <- getMatrixSet(
  JASPAR2020,
  opts = list(
    matrixtype = "PFM",
    tax_group = "vertebrates"
  )
)

motif_names <- vapply(pfms, name, character(1))
fam <- motif_family(motif_names)

cat("\n===== MOTIFS PER FAMILY =====\n")
print(table(factor(fam, levels = families), useNA = "no"))

pwms <- lapply(
  pfms,
  function(pfm) {
    TFBSTools::Matrix(toPWM(pfm))
  }
)

family_presence <- function(seqs, idx) {
  vapply(
    seq_along(seqs),
    function(i) {
      any(
        vapply(
          idx,
          function(j) {
            length(
              matchPWM(
                pwms[[j]],
                seqs[[i]],
                min.score = "85%"
              )
            ) > 0L
          },
          logical(1)
        )
      )
    },
    logical(1)
  )
}

results <- vector("list", length(families))

for (k in seq_along(families)) {
  f <- families[k]
  idx <- which(fam == f)

  if (!length(idx)) {
    next
  }

  a <- family_presence(opp_seq, idx)
  b <- family_presence(con_seq, idx)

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

  results[[k]] <- data.table(
    family = f,
    n_JASPAR_motifs = length(idx),
    opposite_with_family = sum(a),
    opposite_total = length(a),
    concordant_with_family = sum(b),
    concordant_total = length(b),
    opposite_fraction = mean(a),
    concordant_fraction = mean(b),
    odds_ratio = unname(ft$estimate),
    pvalue = ft$p.value
  )
}

res <- rbindlist(
  results,
  use.names = TRUE,
  fill = TRUE
)

res[, padj := p.adjust(pvalue, method = "BH")]
res[, log2_odds_ratio := log2(odds_ratio)]

setorder(res, pvalue)

fwrite(res, out_file, sep = "\t")

cat("\n===== MOTIF FAMILY ENRICHMENT =====\n")

print(
  res[, .(
    family,
    n_JASPAR_motifs,
    opposite_with_family,
    opposite_total,
    concordant_with_family,
    concordant_total,
    log2_odds_ratio,
    pvalue,
    padj
  )]
)

cat("\nFDR < 0.05:", sum(res$padj < 0.05, na.rm = TRUE), "\n")
cat("Wrote:", out_file, "\n")
