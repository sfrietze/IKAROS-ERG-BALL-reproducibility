#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IKdata)
})

## ------------------------------------------------------------
## Inputs
## ------------------------------------------------------------

target_gene <- "ERG"

loop_file <- paste0(
  "output/figure6/source_data/",
  "Figure6G_significant_loops_FDR005.tsv"
)

## Same ERG interval as current locus figure
erg_chr <- "chr21"
erg_start <- 38371790L
erg_end <- 38525000L

## +/- 10 kb around ERG TSS for promoter-contacting loops
promoter_flank_bp <- 10000L

## ------------------------------------------------------------
## Read significant differential loops
## ------------------------------------------------------------

loops <- fread(loop_file)

cat("\nLOOP TABLE COLUMNS:\n")
print(names(loops))

## Anchor centers
loops[, `:=`(
  x1 = (start1 + end1) / 2,
  x2 = (start2 + end2) / 2
)]

## ------------------------------------------------------------
## ERG annotation / TSS
## ------------------------------------------------------------

ex_all <- IKdata::rna.reference(
  feature.type = "exon"
)

erg_gr <- ex_all[
  !is.na(ex_all$gene_name) &
    ex_all$gene_name == target_gene
]

if (!length(erg_gr)) {
  stop("ERG not found in IKdata reference")
}

erg_range <- range(
  erg_gr,
  ignore.strand = TRUE
)

erg_strand <- as.character(
  unique(strand(erg_gr))
)[1]

erg_tss <- if (erg_strand == "-") {
  end(erg_range)
} else {
  start(erg_range)
}

promoter_start <- max(
  1L,
  erg_tss - promoter_flank_bp
)

promoter_end <-
  erg_tss + promoter_flank_bp

cat(
  "\n============================================\n",
  "ERG ANNOTATION\n",
  "============================================\n",
  "Gene: ",
  as.character(seqnames(erg_range))[1],
  ":",
  start(erg_range),
  "-",
  end(erg_range),
  "\n",
  "Strand: ",
  erg_strand,
  "\n",
  "TSS: ",
  erg_tss,
  "\n",
  "Promoter window: ",
  promoter_start,
  "-",
  promoter_end,
  "\n",
  sep = ""
)

## ------------------------------------------------------------
## All significant loops touching the displayed ERG locus
##
## Include loop if EITHER anchor overlaps the locus.
## ------------------------------------------------------------

erg_locus_loops <- loops[
  chr1 == erg_chr &
    chr2 == erg_chr &
    (
      (
        end1 >= erg_start &
        start1 <= erg_end
      ) |
      (
        end2 >= erg_start &
        start2 <= erg_end
      )
    )
]

cat(
  "\n============================================\n",
  "SIGNIFICANT LOOPS TOUCHING ERG LOCUS\n",
  "============================================\n\n"
)

print(
  erg_locus_loops[
    order(direction, start1, start2)
  ]
)

cat(
  "\nSUMMARY:\n"
)

print(
  erg_locus_loops[
    ,
    .N,
    by = direction
  ]
)

## ------------------------------------------------------------
## Significant loops with BOTH anchors inside displayed locus
## ------------------------------------------------------------

erg_internal_loops <- loops[
  chr1 == erg_chr &
    chr2 == erg_chr &
    start1 <= erg_end &
    end1 >= erg_start &
    start2 <= erg_end &
    end2 >= erg_start
]

cat(
  "\n============================================\n",
  "SIGNIFICANT LOOPS WITH BOTH ANCHORS IN ERG LOCUS\n",
  "============================================\n\n"
)

print(
  erg_internal_loops[
    order(direction, start1, start2)
  ]
)

cat(
  "\nSUMMARY:\n"
)

print(
  erg_internal_loops[
    ,
    .N,
    by = direction
  ]
)

## ------------------------------------------------------------
## Significant loops contacting ERG promoter
## ------------------------------------------------------------

erg_promoter_loops <- loops[
  chr1 == erg_chr &
    chr2 == erg_chr &
    (
      (
        end1 >= promoter_start &
        start1 <= promoter_end
      ) |
      (
        end2 >= promoter_start &
        start2 <= promoter_end
      )
    )
]

cat(
  "\n============================================\n",
  "SIGNIFICANT LOOPS CONTACTING ERG PROMOTER\n",
  "============================================\n\n"
)

print(
  erg_promoter_loops[
    order(direction, start1, start2)
  ]
)

cat(
  "\nSUMMARY:\n"
)

print(
  erg_promoter_loops[
    ,
    .N,
    by = direction
  ]
)

## ------------------------------------------------------------
## Distal anchor positions for promoter-contacting loops
## Useful for choosing locus plotting boundaries
## ------------------------------------------------------------

if (nrow(erg_promoter_loops)) {

  distal <- rbindlist(
    lapply(
      seq_len(nrow(erg_promoter_loops)),
      function(i) {

        x <- erg_promoter_loops[i]

        anchor1_promoter <-
          x$end1 >= promoter_start &&
          x$start1 <= promoter_end

        anchor2_promoter <-
          x$end2 >= promoter_start &&
          x$start2 <= promoter_end

        if (anchor1_promoter && !anchor2_promoter) {

          data.table(
            loop_id = x$loop_id,
            direction = x$direction,
            distal_chr = x$chr2,
            distal_start = x$start2,
            distal_end = x$end2
          )

        } else if (
          anchor2_promoter &&
          !anchor1_promoter
        ) {

          data.table(
            loop_id = x$loop_id,
            direction = x$direction,
            distal_chr = x$chr1,
            distal_start = x$start1,
            distal_end = x$end1
          )

        } else {

          data.table(
            loop_id = x$loop_id,
            direction = x$direction,
            distal_chr = NA_character_,
            distal_start = NA_integer_,
            distal_end = NA_integer_
          )
        }
      }
    )
  )

  cat(
    "\n============================================\n",
    "DISTAL ANCHORS OF ERG PROMOTER LOOPS\n",
    "============================================\n\n"
  )

  print(
    distal[
      order(direction, distal_start)
    ]
  )
}

## ------------------------------------------------------------
## Export
## ------------------------------------------------------------

outdir <- "output/figure6/source_data"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  erg_locus_loops,
  file.path(
    outdir,
    "ERG_locus_significant_H3K27ac_HiChIP_loops.tsv"
  ),
  sep = "\t"
)

fwrite(
  erg_internal_loops,
  file.path(
    outdir,
    "ERG_locus_internal_significant_H3K27ac_HiChIP_loops.tsv"
  ),
  sep = "\t"
)

fwrite(
  erg_promoter_loops,
  file.path(
    outdir,
    "ERG_promoter_significant_H3K27ac_HiChIP_loops.tsv"
  ),
  sep = "\t"
)

cat(
  "\nERG loop scan complete.\n"
)
