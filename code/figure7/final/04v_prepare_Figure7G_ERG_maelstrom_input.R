#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
})

infile <- "output/figure7/final/source_data/Figure7G_ERG_control_peak_motif_QC.tsv"
outfile <- "output/figure7/final/source_data/Figure7G_ERG_Opposite_vs_Concordant_maelstrom_input.tsv"

x <- fread(infile)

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

canonical <- paste0("chr", c(1:22, "X", "Y"))

opp <- opp[
  as.character(seqnames(opp)) %in% canonical
]

con <- con[
  as.character(seqnames(con)) %in% canonical
]

out <- rbind(
  data.table(
    loc = key(opp),
    cluster = "Opposite"
  ),
  data.table(
    loc = key(con),
    cluster = "Concordant"
  )
)

stopifnot(
  sum(out$cluster == "Opposite") == 25L,
  sum(out$cluster == "Concordant") == 109L,
  uniqueN(out$loc) == 134L
)

dir.create(
  dirname(outfile),
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  out,
  outfile,
  sep = "\t"
)

cat("Opposite:", sum(out$cluster == "Opposite"), "\n")
cat("Concordant:", sum(out$cluster == "Concordant"), "\n")
cat("Total:", nrow(out), "\n")
cat("Wrote:", outfile, "\n")
