#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
})

src <- "output/figure6/final/source_data"
out <- "output/figure6/final/source_data"

x <- fread(
  file.path(
    src,
    "Figure6D_differential_enhancer_anchor_regulatory_state.tsv"
  )
)

x <- x[
  anchor_direction %chin% c(
    "Loss",
    "Gain"
  )
]

gr <- GRanges(
  seqnames = x$chr,
  ranges = IRanges(
    x$start,
    x$end
  )
)

read_bed <- function(f) {
  z <- fread(
    f,
    header = FALSE
  )

  GRanges(
    seqnames = z[[1]],
    ranges = IRanges(
      as.integer(z[[2]]) + 1L,
      as.integer(z[[3]])
    )
  )
}

peak_files <- list(
  IKAROS_CON_only =
    "output/figure3/figure3b_peak_groups/IKAROS_CON_only.bed",
  IKAROS_IK1_only =
    "output/figure3/figure3b_peak_groups/IKAROS_IK1_only.bed",
  IKAROS_shared =
    "output/figure3/figure3b_peak_groups/IKAROS_shared.bed",
  ERG_CON_only =
    "output/figure3/figure3b_peak_groups/ERG_CON_only.bed",
  ERG_IK1_only =
    "output/figure3/figure3b_peak_groups/ERG_IK1_only.bed",
  ERG_shared =
    "output/figure3/figure3b_peak_groups/ERG_shared.bed"
)

for (nm in names(peak_files)) {

  pg <- read_bed(
    peak_files[[nm]]
  )

  h <- findOverlaps(
    gr,
    pg,
    ignore.strand = TRUE
  )

  x[
    ,
    (nm) := FALSE
  ]

  x[
    unique(queryHits(h)),
    (nm) := TRUE
  ]
}

x[
  ,
  IKAROS_state := fifelse(
    IKAROS_IK1_only,
    "IK1-specific",
    fifelse(
      IKAROS_CON_only,
      "CON-specific",
      fifelse(
        IKAROS_shared,
        "Shared",
        "No peak"
      )
    )
  )
]

x[
  ,
  ERG_state := fifelse(
    ERG_IK1_only,
    "IK1-specific",
    fifelse(
      ERG_CON_only,
      "CON-specific",
      fifelse(
        ERG_shared,
        "Shared",
        "No peak"
      )
    )
  )
]

state_long <- rbind(
  x[
    ,
    .(
      anchor_id,
      anchor_direction,
      TF = "IKAROS",
      state = IKAROS_state
    )
  ],
  x[
    ,
    .(
      anchor_id,
      anchor_direction,
      TF = "ERG",
      state = ERG_state
    )
  ]
)

summary_dt <- state_long[
  ,
  .N,
  by = .(
    TF,
    anchor_direction,
    state
  )
]

summary_dt[
  ,
  total := sum(N),
  by = .(
    TF,
    anchor_direction
  )
]

summary_dt[
  ,
  percent := 100 * N / total
]

states_to_test <- c(
  "CON-specific",
  "IK1-specific",
  "Shared"
)

stats <- rbindlist(
  lapply(
    unique(state_long$TF),
    function(tf) {

      rbindlist(
        lapply(
          states_to_test,
          function(st) {

            loss_in <- state_long[
              TF == tf &
              anchor_direction == "Loss" &
              state == st,
              .N
            ]

            gain_in <- state_long[
              TF == tf &
              anchor_direction == "Gain" &
              state == st,
              .N
            ]

            loss_total <- state_long[
              TF == tf &
              anchor_direction == "Loss",
              .N
            ]

            gain_total <- state_long[
              TF == tf &
              anchor_direction == "Gain",
              .N
            ]

            ft <- fisher.test(
              matrix(
                c(
                  loss_in,
                  loss_total - loss_in,
                  gain_in,
                  gain_total - gain_in
                ),
                nrow = 2,
                byrow = TRUE
              )
            )

            data.table(
              TF = tf,
              state = st,
              loss_n = loss_in,
              loss_total = loss_total,
              loss_percent =
                100 * loss_in / loss_total,
              gain_n = gain_in,
              gain_total = gain_total,
              gain_percent =
                100 * gain_in / gain_total,
              odds_ratio_loss_vs_gain =
                unname(ft$estimate),
              pvalue = ft$p.value
            )
          }
        )
      )
    }
  )
)

stats[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

fwrite(
  x,
  file.path(
    out,
    "Figure6D_enhancer_anchor_TF_peak_states.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    out,
    "Figure6D_TF_peak_state_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  stats,
  file.path(
    out,
    "Figure6D_TF_peak_state_statistics.tsv"
  ),
  sep = "\t"
)

cat("\n===== TF PEAK STATES =====\n")
print(
  summary_dt[
    order(
      TF,
      anchor_direction,
      -percent
    )
  ]
)

cat("\n===== TF PEAK STATE STATISTICS =====\n")
print(
  stats[
    order(FDR)
  ]
)
