#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
})

anchor_file <- paste0(
  "output/figure6/source_data/",
  "Figure6_differential_region_anchor_annotations.tsv"
)

erg_dir <- "data/figure3/erg"

out_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_differential_anchors_replicate_supported_ERG.tsv.gz"
)

anchors <- fread(anchor_file)

stopifnot(
  all(c(
    "domain_id",
    "anchor",
    "chr",
    "start",
    "end",
    "H3K27ac_down",
    "H3K27ac_up"
  ) %in% names(anchors))
)

files <- c(
  CON_rep1 =
    "CTRL_ERG_rep1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed",
  CON_rep2 =
    "CTRL_ERG_rep2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed",
  IK1_rep1 =
    "IK1_ERG_rep1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed",
  IK1_rep2 =
    "IK1_ERG_rep2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed"
)

anchor_gr <- GRanges(
  seqnames = anchors$chr,
  ranges = IRanges(
    start = anchors$start,
    end = anchors$end
  )
)

annotate_sample <- function(file, sample_name) {

  p <- fread(
    file.path(
      erg_dir,
      file
    )
  )

  # narrowPeak/BED starts are 0-based.
  pg <- GRanges(
    seqnames = p$V1,
    ranges = IRanges(
      start = p$V2 + 1L,
      end = p$V3
    )
  )

  hits <- findOverlaps(
    anchor_gr,
    pg,
    ignore.strand = TRUE
  )

  hit_anchor <- unique(
    queryHits(hits)
  )

  out <- logical(
    length(anchor_gr)
  )

  out[hit_anchor] <- TRUE

  out
}

for (nm in names(files)) {

  anchors[
    ,
    (paste0(
      "ERG_",
      nm
    )) := annotate_sample(
      files[[nm]],
      nm
    )
  ]
}

anchors[
  ,
  ERG_CON_nrep :=
    as.integer(ERG_CON_rep1) +
    as.integer(ERG_CON_rep2)
]

anchors[
  ,
  ERG_IK1_nrep :=
    as.integer(ERG_IK1_rep1) +
    as.integer(ERG_IK1_rep2)
]

anchors[
  ,
  ERG_CON_reproducible :=
    ERG_CON_nrep == 2L
]

anchors[
  ,
  ERG_IK1_reproducible :=
    ERG_IK1_nrep == 2L
]

anchors[
  ,
  ERG_replicate_state := fifelse(
    ERG_CON_reproducible &
      !ERG_IK1_reproducible,
    "CON_only",
    fifelse(
      !ERG_CON_reproducible &
        ERG_IK1_reproducible,
      "IK1_only",
      fifelse(
        ERG_CON_reproducible &
          ERG_IK1_reproducible,
        "Shared",
        "Not_reproducible"
      )
    )
  )
]

fwrite(
  anchors,
  out_file,
  sep = "\t"
)

cat("\n===== ALL DIFFERENTIAL ANCHORS =====\n")

print(
  anchors[
    ,
    .N,
    by = ERG_replicate_state
  ][order(-N)]
)

cat("\n===== H3K27ac-DOWN ANCHORS =====\n")

print(
  anchors[
    H3K27ac_down == TRUE,
    .N,
    by = ERG_replicate_state
  ][order(-N)]
)

cat("\n===== H3K27ac-UP ANCHORS =====\n")

print(
  anchors[
    H3K27ac_up == TRUE,
    .N,
    by = ERG_replicate_state
  ][order(-N)]
)

cat("\n===== ITGA6 DOMAIN 585 =====\n")

print(
  anchors[
    domain_id == 585,
    .(
      anchor,
      anchor_degree,
      H3K27ac_down,
      H3K27ac_up,
      ERG_CON_rep1,
      ERG_CON_rep2,
      ERG_IK1_rep1,
      ERG_IK1_rep2,
      ERG_CON_nrep,
      ERG_IK1_nrep,
      ERG_replicate_state
    )
  ]
)

cat("\nWritten:\n")
cat(out_file, "\n")
