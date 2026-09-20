#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
})

# Existing Figure 6 enhancer-anchor outputs

anchor_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7D_enhancer_anchor_TF_peak_states.tsv"
)

summary_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7D_TF_peak_state_summary.tsv"
)

stats_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7D_TF_peak_state_statistics.tsv"
)

stopifnot(
  file.exists(anchor_file),
  file.exists(summary_file),
  file.exists(stats_file)
)

x <- fread(anchor_file)

cat("\n===== EXISTING ANCHOR TABLE COLUMNS =====\n")
print(names(x))

# Detect genomic columns

chr_col <- intersect(
  c("chr", "chrom", "seqnames"),
  names(x)
)[1]

start_col <- intersect(
  c("start", "anchor_start"),
  names(x)
)[1]

end_col <- intersect(
  c("end", "anchor_end"),
  names(x)
)[1]

direction_col <- intersect(
  c(
    "anchor_direction",
    "direction",
    "loop_direction",
    "interaction_direction"
  ),
  names(x)
)[1]

if (
  is.na(chr_col) ||
  is.na(start_col) ||
  is.na(end_col) ||
  is.na(direction_col)
) {
  stop(
    "Could not identify chr/start/end/direction columns.\n",
    "Columns are:\n",
    paste(names(x), collapse = ", ")
  )
}

cat(
  "\nUsing columns:\n",
  " chr       = ", chr_col, "\n",
  " start     = ", start_col, "\n",
  " end       = ", end_col, "\n",
  " direction = ", direction_col, "\n",
  sep = ""
)

# CTCF replicate narrowPeak files

ctcf_files <- c(
  CON_rep1 =
    "/slipstream/home/joeboyd/R/IKdata.big_data/ChIPseq/induction.round4_swapfix/MXP5_CTCF_UN_rep1_swapfixed.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",

  CON_rep2 =
    "/slipstream/home/joeboyd/R/IKdata.big_data/ChIPseq/induction.round4_swapfix/MXP5_CTCF_UN_rep2_swapfixed.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",

  IK1_rep1 =
    "/slipstream/home/joeboyd/R/IKdata.big_data/ChIPseq/induction.round4_swapfix/MXP5_CTCF_DOX_rep1_swapfixed.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak",

  IK1_rep2 =
    "/slipstream/home/joeboyd/R/IKdata.big_data/ChIPseq/induction.round4_swapfix/MXP5_CTCF_DOX_rep2_swapfixed.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak"
)

stopifnot(
  all(file.exists(ctcf_files))
)

ctcf <- lapply(
  ctcf_files,
  rtracklayer::import
)

# Anchor GRanges

agr <- GRanges(
  seqnames = x[[chr_col]],
  ranges = IRanges(
    start = x[[start_col]],
    end = x[[end_col]]
  )
)

# Replicate overlaps

for (nm in names(ctcf)) {

  x[
    ,
    (paste0("CTCF_", nm)) :=
      countOverlaps(
        agr,
        ctcf[[nm]],
        ignore.strand = TRUE
      ) > 0
  ]
}

x[
  ,
  CTCF_CON_reproducible :=
    CTCF_CON_rep1 &
    CTCF_CON_rep2
]

x[
  ,
  CTCF_IK1_reproducible :=
    CTCF_IK1_rep1 &
    CTCF_IK1_rep2
]

x[
  ,
  CTCF_state := fifelse(
    CTCF_CON_reproducible &
      CTCF_IK1_reproducible,
    "Shared",

    fifelse(
      CTCF_CON_reproducible &
        !CTCF_IK1_reproducible,
      "CON-specific",

      fifelse(
        !CTCF_CON_reproducible &
          CTCF_IK1_reproducible,
        "IK1-specific",
        "No peak"
      )
    )
  )
]

cat("\n===== CTCF STATES BY LOOP DIRECTION =====\n")

print(
  x[
    ,
    .N,
    by = c(
      direction_col,
      "CTCF_state"
    )
  ][order(get(direction_col), CTCF_state)]
)

# Long table for CTCF

ctcf_long <- x[
  ,
  .(
    TF = "CTCF",
    state = CTCF_state,
    direction = as.character(
      get(direction_col)
    )
  )
]

# Restrict inferential comparison to Loss / Gain.
ctcf_test <- ctcf_long[
  direction %chin% c(
    "Loss",
    "Gain"
  )
]

# Summary table

ctcf_summary <- ctcf_test[
  ,
  .N,
  by = .(
    TF,
    state,
    direction
  )
]

ctcf_summary[
  ,
  total := sum(N),
  by = .(
    TF,
    direction
  )
]

ctcf_summary[
  ,
  percent := 100 * N / total
]

cat("\n===== CTCF SUMMARY =====\n")
print(ctcf_summary)

# Fisher tests: Loss versus Gain for each state

states <- c(
  "CON-specific",
  "Shared",
  "IK1-specific"
)

ctcf_stats <- rbindlist(
  lapply(
    states,
    function(st) {

      loss_yes <- ctcf_test[
        direction == "Loss" &
          state == st,
        .N
      ]

      loss_total <- ctcf_test[
        direction == "Loss",
        .N
      ]

      gain_yes <- ctcf_test[
        direction == "Gain" &
          state == st,
        .N
      ]

      gain_total <- ctcf_test[
        direction == "Gain",
        .N
      ]

      tab <- matrix(
        c(
          loss_yes,
          loss_total - loss_yes,
          gain_yes,
          gain_total - gain_yes
        ),
        nrow = 2,
        byrow = TRUE
      )

      ft <- fisher.test(tab)

      ci <- unname(ft$conf.int)

      data.table(
        TF = "CTCF",
        state = st,

        loss_yes = loss_yes,
        loss_total = loss_total,

        gain_yes = gain_yes,
        gain_total = gain_total,

        odds_ratio_loss_vs_gain =
          unname(ft$estimate),

        conf_low = ci[1],
        conf_high = ci[2],

        pvalue = ft$p.value
      )
    }
  )
)

ctcf_stats[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

# Match the existing Figure7 TF statistics schema.
setnames(
  ctcf_stats,
  old = c(
    "loss_yes",
    "gain_yes"
  ),
  new = c(
    "loss_n",
    "gain_n"
  )
)

ctcf_stats[
  ,
  `:=`(
    loss_percent =
      100 * loss_n / loss_total,

    gain_percent =
      100 * gain_n / gain_total
  )
]

cat("\n===== CTCF LOSS-vs-GAIN FISHER TESTS =====\n")
print(ctcf_stats)

# Export standalone CTCF tables

outdir <- "output/figure7/final/source_data"

fwrite(
  x,
  file.path(
    outdir,
    "Figure7D_enhancer_anchor_CTCF_peak_states.tsv"
  ),
  sep = "\t"
)

fwrite(
  ctcf_summary,
  file.path(
    outdir,
    "Figure7D_CTCF_peak_state_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  ctcf_stats,
  file.path(
    outdir,
    "Figure7D_CTCF_peak_state_statistics.tsv"
  ),
  sep = "\t"
)

# Append into existing summary/stat tables while preserving
# their original schemas.

old_summary <- fread(summary_file)
old_stats <- fread(stats_file)

cat("\n===== EXISTING SUMMARY COLUMNS =====\n")
print(names(old_summary))

cat("\n===== EXISTING STATS COLUMNS =====\n")
print(names(old_stats))

# Match summary schema

new_summary <- copy(ctcf_summary)

missing_summary_cols <- setdiff(
  names(old_summary),
  names(new_summary)
)

for (cc in missing_summary_cols) {
  new_summary[, (cc) := NA]
}

extra_summary_cols <- setdiff(
  names(new_summary),
  names(old_summary)
)

if (length(extra_summary_cols)) {
  new_summary[, (extra_summary_cols) := NULL]
}

setcolorder(
  new_summary,
  names(old_summary)
)

old_summary <- old_summary[
  TF != "CTCF"
]

combined_summary <- rbind(
  old_summary,
  new_summary,
  fill = TRUE
)

fwrite(
  combined_summary,
  summary_file,
  sep = "\t"
)

# Match statistics schema

new_stats <- copy(ctcf_stats)

missing_stats_cols <- setdiff(
  names(old_stats),
  names(new_stats)
)

for (cc in missing_stats_cols) {
  new_stats[, (cc) := NA]
}

extra_stats_cols <- setdiff(
  names(new_stats),
  names(old_stats)
)

if (length(extra_stats_cols)) {
  new_stats[, (extra_stats_cols) := NULL]
}

setcolorder(
  new_stats,
  names(old_stats)
)

old_stats <- old_stats[
  TF != "CTCF"
]

combined_stats <- rbind(
  old_stats,
  new_stats,
  fill = TRUE
)

fwrite(
  combined_stats,
  stats_file,
  sep = "\t"
)

cat(
  "\nCTCF appended to existing Figure 6 TF-state ",
  "summary/statistics tables.\n",
  sep = ""
)
