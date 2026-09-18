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
out_file <- "output/figure7/final/source_data/Figure7G_Opposite_vs_Concordant_ERG_peak_summit_motif_context.tsv"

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
  unique(
    x[
      motif_group == "Opposite",
      .(chr, peak_start, peak_end)
    ]
  )
)

con <- make_regions(
  unique(
    x[
      motif_group == "Concordant",
      .(chr, peak_start, peak_end)
    ]
  )
)

key <- function(gr) {
  paste0(
    seqnames(gr), ":",
    start(gr), "-",
    end(gr)
  )
}

shared <- intersect(
  key(opp),
  key(con)
)

opp <- opp[!key(opp) %in% shared]
con <- con[!key(con) %in% shared]

canonical <- paste0(
  "chr",
  c(1:22, "X", "Y")
)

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

cat("\n===== REGIONS =====\n")
cat("Opposite:", length(opp_seq), "\n")
cat("Concordant:", length(con_seq), "\n")

pfms <- getMatrixSet(
  JASPAR2020,
  opts = list(
    matrixtype = "PFM",
    tax_group = "vertebrates"
  )
)

motif_names <- vapply(
  pfms,
  name,
  character(1)
)

family <- rep(
  NA_character_,
  length(motif_names)
)

family[
  grepl("^IKZF1$", motif_names, ignore.case = TRUE)
] <- "IKZF1"

family[
  grepl("^RUNX", motif_names, ignore.case = TRUE)
] <- "RUNX"

family[
  grepl("^IRF[0-9]*$", motif_names, ignore.case = TRUE)
] <- "IRF"

family[
  grepl("^STAT[0-9]*$", motif_names, ignore.case = TRUE)
] <- "STAT"

family[
  grepl(
    "^(FOS|JUN|FOSL|JUND|JDP|BATF|ATF3)",
    motif_names,
    ignore.case = TRUE
  )
] <- "AP1"

family[
  grepl(
    "^(REL|RELA|RELB|NFKB)",
    motif_names,
    ignore.case = TRUE
  )
] <- "NFkB"

family[
  grepl(
    "^(KLF|SP[0-9])",
    motif_names,
    ignore.case = TRUE
  )
] <- "KLF/SP"

target_families <- c(
  "IKZF1",
  "RUNX",
  "IRF",
  "STAT",
  "AP1",
  "NFkB",
  "KLF/SP"
)

pwms <- lapply(
  pfms,
  function(pfm) {
    TFBSTools::Matrix(
      toPWM(pfm)
    )
  }
)

family_presence <- function(seq, fam_name) {
  idx <- which(
    family == fam_name
  )

  if (!length(idx)) {
    return(FALSE)
  }

  any(
    vapply(
      idx,
      function(j) {
        length(
          matchPWM(
            pwms[[j]],
            seq,
            min.score = "85%"
          )
        ) > 0L
      },
      logical(1)
    )
  )
}

results <- vector(
  "list",
  length(target_families)
)

for (k in seq_along(target_families)) {
  fam_name <- target_families[k]

  a <- vapply(
    seq_along(opp_seq),
    function(i) {
      family_presence(
        opp_seq[[i]],
        fam_name
      )
    },
    logical(1)
  )

  b <- vapply(
    seq_along(con_seq),
    function(i) {
      family_presence(
        con_seq[[i]],
        fam_name
      )
    },
    logical(1)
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

  results[[k]] <- data.table(
    family = fam_name,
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

res <- rbindlist(results)

res[, padj := p.adjust(
  pvalue,
  method = "BH"
)]

res[, log2_odds_ratio := log2(
  odds_ratio
)]

setorder(
  res,
  pvalue
)

fwrite(
  res,
  out_file,
  sep = "\t"
)

cat("\n===== ERG PEAK-CENTERED MOTIF CONTEXT =====\n")

print(
  res[
    ,
    .(
      family,
      opposite_with_family,
      opposite_total,
      concordant_with_family,
      concordant_total,
      log2_odds_ratio,
      pvalue,
      padj
    )
  ]
)

cat(
  "\nFDR < 0.05:",
  sum(
    res$padj < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Wrote:",
  out_file,
  "\n"
)
