suppressPackageStartupMessages({
  library(data.table)
  library(dthic)
})

hic_file <- Sys.getenv(
  "HICHIP_POOLED_Z_RDS",
  unset = paste0(
    "/slipstream/home/joeboyd/",
    "R_workspace.combined/IKdata.big_data/HiChIP/",
    "withRound2.n_160000000.seed_0.hic_mats_pooled_z.Rds"
  )
)

hic <- readRDS(hic_file)

ctrl_obj <- hic$CTRL_pooled
ik1_obj <- hic$IK1_pooled

cat("=== PARAMETERS ===\n")
print(ctrl_obj@parameters)

cat("\n=== CTRL hic_1d ===\n")
ctrl_1d <- as.data.table(ctrl_obj@hic_1d)
print(names(ctrl_1d))
print(head(ctrl_1d, 5))
cat("rows:", nrow(ctrl_1d), "\n")

cat("\n=== IK1 hic_1d ===\n")
ik1_1d <- as.data.table(ik1_obj@hic_1d)
print(names(ik1_1d))
print(head(ik1_1d, 5))
cat("rows:", nrow(ik1_1d), "\n")

if (!identical(
  ctrl_1d[, .(seqnames, start, end)],
  ik1_1d[, .(seqnames, start, end)]
)) {
  stop("CTRL and IK1 hic_1d bin definitions are not identical.")
}

bins <- copy(ctrl_1d)
bins[, bin_id := .I]

ctrl <- as.data.table(ctrl_obj@hic_2d)[
  ,
  .(i, j, val_ctrl = val)
]

ik1 <- as.data.table(ik1_obj@hic_2d)[
  ,
  .(i, j, val_ik1 = val)
]

annotate_pairs <- function(dt) {
  dt[
    ,
    `:=`(
      chr_i = as.character(bins$seqnames[i]),
      pos_i = bins$start[i],
      chr_j = as.character(bins$seqnames[j]),
      pos_j = bins$start[j]
    )
  ]
  dt
}

ctrl <- annotate_pairs(ctrl)
ik1 <- annotate_pairs(ik1)

regions <- data.table(
  region = c(
    "broad",
    "CCDC26"
  ),
  chr = "chr8",
  start = c(
    127000000L,
    129350000L
  ),
  end = c(
    130000000L,
    129750000L
  )
)

for (k in seq_len(nrow(regions))) {
  z <- regions[k]

  cdt <- ctrl[
    chr_i == z$chr &
      chr_j == z$chr &
      pos_i >= z$start &
      pos_i <= z$end &
      pos_j >= z$start &
      pos_j <= z$end
  ]

  idt <- ik1[
    chr_i == z$chr &
      chr_j == z$chr &
      pos_i >= z$start &
      pos_i <= z$end &
      pos_j >= z$start &
      pos_j <= z$end
  ]

  m <- merge(
    cdt[, .(i, j, val_ctrl)],
    idt[, .(i, j, val_ik1)],
    by = c("i", "j"),
    all = TRUE
  )

  m[
    ,
    presence := fifelse(
      !is.na(val_ctrl) &
        !is.na(val_ik1),
      "both",
      fifelse(
        !is.na(val_ctrl),
        "CTRL_only",
        "IK1_only"
      )
    )
  ]

  cat(
    "\n=== ",
    z$region,
    " ",
    z$chr,
    ":",
    z$start,
    "-",
    z$end,
    " ===\n",
    sep = ""
  )

  print(
    m[
      ,
      .N,
      by = presence
    ][
      ,
      fraction := N / sum(N)
    ][
      order(-N)
    ]
  )

  common <- m[
    presence == "both"
  ]

  if (nrow(common)) {
    common[
      ,
      delta_z := val_ik1 - val_ctrl
    ]

    cat("\nCommon-pair delta-z summary:\n")
    print(summary(common$delta_z))
  }
}
