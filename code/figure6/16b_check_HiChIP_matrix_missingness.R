suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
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

ctrl <- as.data.table(hic$CTRL_pooled@hic_2d)[, .(i, j, ctrl = val)]
ik1  <- as.data.table(hic$IK1_pooled@hic_2d)[, .(i, j, ik1 = val)]

cat("CTRL columns/summary\n")
print(names(as.data.table(hic$CTRL_pooled@hic_2d)))
print(summary(ctrl$ctrl))

cat("\nIK1 columns/summary\n")
print(names(as.data.table(hic$IK1_pooled@hic_2d)))
print(summary(ik1$ik1))

x <- merge(
  ctrl,
  ik1,
  by = c("i", "j"),
  all = TRUE
)

x[, presence := fifelse(
  !is.na(ctrl) & !is.na(ik1), "both",
  fifelse(!is.na(ctrl), "CTRL_only", "IK1_only")
)]

cat("\nGenome-wide matrix-pair presence\n")
print(x[, .N, by = presence][order(-N)])

cat("\nGenome-wide fractions\n")
print(
  x[, .N, by = presence][
    , fraction := N / sum(N)
  ][order(-N)]
)

regions <- data.table(
  region = c("broad", "CCDC26"),
  chr = "chr8",
  start = c(127000000L, 129350000L),
  end = c(130000000L, 129750000L)
)

get_chr8_bin_range <- function(mat, start_bp, end_bp) {
  obj <- as.data.table(mat@hic_2d)

  attrs <- attributes(mat)

  cat(
    "\nMatrix object class:",
    paste(class(mat), collapse = ", "),
    "\n"
  )

  cat(
    "Slots:",
    paste(slotNames(mat), collapse = ", "),
    "\n"
  )

  invisible(NULL)
}

cat("\nObject metadata\n")
get_chr8_bin_range(
  hic$CTRL_pooled,
  129350000L,
  129750000L
)

cat("\nRegions intended for plotting\n")
print(regions)

cat(
  "\nIMPORTANT: genome-wide presence counts above determine whether\n",
  "zero-filling is a minor sparse-storage issue or a major source\n",
  "of the apparent differential signal.\n",
  sep = ""
)
