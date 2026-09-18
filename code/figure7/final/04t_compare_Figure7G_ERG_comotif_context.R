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
out_file <- "output/figure7/final/source_data/Figure7G_Opposite_vs_Concordant_ERG_comotif_context.tsv"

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

ets_names <- c(
  "ERG",
  "ETS1",
  "ETS2",
  "FLI1",
  "ETV1",
  "ETV2",
  "ETV3",
  "ETV4",
  "ETV5",
  "ETV6",
  "ELK1",
  "ELK3",
  "ELK4",
  "FEV",
  "SPI1",
  "SPIB",
  "SPIC",
  "EWSR1-FLI1"
)

family <- rep(
  NA_character_,
  length(motif_names)
)

family[
  motif_names %chin% ets_names
] <- "ETS_anchor"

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

ets_idx <- which(
  family == "ETS_anchor"
)

stopifnot(
  length(ets_idx) > 0L
)

find_hits <- function(seq, idx) {
  out <- integer()

  for (j in idx) {
    h <- matchPWM(
      pwms[[j]],
      seq,
      min.score = "85%"
    )

    if (length(h)) {
      out <- c(
        out,
        start(h)
      )
    }
  }

  unique(out)
}

family_near_ets <- function(seq, fam_name) {
  ets_hits <- find_hits(
    seq,
    ets_idx
  )

  if (!length(ets_hits)) {
    return(FALSE)
  }

  idx <- which(
    family == fam_name
  )

  if (!length(idx)) {
    return(FALSE)
  }

  co_hits <- find_hits(
    seq,
    idx
  )

  if (!length(co_hits)) {
    return(FALSE)
  }

  any(
    abs(
      outer(
        ets_hits,
        co_hits,
        "-"
      )
    ) <= 100
  )
}

region_has_ets <- function(seq) {
  length(
    find_hits(
      seq,
      ets_idx
    )
  ) > 0L
}

opp_has_ets <- vapply(
  seq_along(opp_seq),
  function(i) {
    region_has_ets(
      opp_seq[[i]]
    )
  },
  logical(1)
)

con_has_ets <- vapply(
  seq_along(con_seq),
  function(i) {
    region_has_ets(
      con_seq[[i]]
    )
  },
  logical(1)
)

cat("\n===== ETS ANCHOR PRESENCE =====\n")
cat(
  "Opposite:",
  sum(opp_has_ets),
  "/",
  length(opp_has_ets),
  "\n"
)
cat(
  "Concordant:",
  sum(con_has_ets),
  "/",
  length(con_has_ets),
  "\n"
)

results <- vector(
  "list",
  length(target_families)
)

for (k in seq_along(target_families)) {
  fam_name <- target_families[k]

  a <- vapply(
    seq_along(opp_seq),
    function(i) {
      family_near_ets(
        opp_seq[[i]],
        fam_name
      )
    },
    logical(1)
  )

  b <- vapply(
    seq_along(con_seq),
    function(i) {
      family_near_ets(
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
    opposite_with_comotif = sum(a),
    opposite_total = length(a),
    concordant_with_comotif = sum(b),
    concordant_total = length(b),
    opposite_fraction = mean(a),
    concordant_fraction = mean(b),
    odds_ratio = unname(ft$estimate),
    pvalue = ft$p.value
  )
}

res <- rbindlist(
  results
)

res[
  ,
  padj := p.adjust(
    pvalue,
    method = "BH"
  )
]

res[
  ,
  log2_odds_ratio := log2(
    odds_ratio
  )
]

setorder(
  res,
  pvalue
)

fwrite(
  res,
  out_file,
  sep = "\t"
)

cat("\n===== ERG-CENTERED CO-MOTIF TEST =====\n")

print(
  res[
    ,
    .(
      family,
      opposite_with_comotif,
      opposite_total,
      concordant_with_comotif,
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
