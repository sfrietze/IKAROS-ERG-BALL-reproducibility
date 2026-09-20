suppressPackageStartupMessages({
  library(GenomicRanges)
  library(dthic)
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

hic_file <- Sys.getenv(
  "HICHIP_POOLED_Z_RDS",
  unset = paste0(
    "/slipstream/home/joeboyd/",
    "R_workspace.combined/IKdata.big_data/HiChIP/",
    "withRound2.n_160000000.seed_0.hic_mats_pooled_z.Rds"
  )
)

if (!file.exists(hic_file)) {
  stop("Missing HiChIP matrix: ", hic_file)
}

outdir <- "output/figure7"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

hic <- readRDS(hic_file)

stopifnot(
  "CTRL_pooled" %in% names(hic),
  "IK1_pooled" %in% names(hic)
)

mat_ctrl <- hic$CTRL_pooled
mat_ik1 <- hic$IK1_pooled

ctrl <- as.data.table(
  mat_ctrl@hic_2d
)[
  ,
  .(
    i,
    j,
    val_ctrl = val
  )
]

ik1 <- as.data.table(
  mat_ik1@hic_2d
)[
  ,
  .(
    i,
    j,
    val_ik1 = val
  )
]

matched <- merge(
  ctrl,
  ik1,
  by = c("i", "j"),
  all = FALSE
)

matched[
  ,
  delta_z := val_ik1 - val_ctrl
]

mat_diff <- mat_ik1

mat_diff@hic_2d <- matched[
  ,
  .(
    i,
    j,
    val = delta_z
  )
]

qgr <- GRanges(
  "chr8",
  IRanges(
    start = 129350000,
    end = 129750000
  )
)

make_absolute_plot <- function(
  mat,
  ylabel,
  limits = c(-2, 2)
) {
  p <- suppressMessages(
    dthic::add_matrix_plot(
      mat,
      qgr = qgr,
      max_dist = width(qgr),
      fill_limits = limits,
      show_insulation_range = FALSE,
      show_min = FALSE
    )
  )

  if (length(p$layers) > 0L) {
    p$layers[[1]]$aes_params$colour <- NA
  }

  p +
    labs(
      x = NULL,
      y = ylabel
    ) +
    theme_minimal(
      base_size = 9
    ) +
    theme(
      panel.grid = element_blank(),
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.y = element_text(
        size = 9
      ),
      axis.text.y = element_text(
        size = 8
      ),
      legend.position = "none",
      plot.margin = margin(
        1,
        3,
        1,
        3
      )
    )
}

make_diff_plot <- function(
  mat,
  limits = c(-2, 2)
) {
  p <- suppressMessages(
    dthic::add_matrix_plot(
      mat,
      qgr = qgr,
      max_dist = width(qgr),
      fill_limits = limits,
      show_insulation_range = FALSE,
      show_min = FALSE
    )
  )

  if (length(p$layers) > 0L) {
    p$layers[[1]]$aes_params$colour <- NA
  }

  p <- suppressMessages(
    p +
      scale_fill_gradient2(
        low = "steelblue",
        mid = "white",
        high = "firebrick",
        midpoint = 0,
        limits = limits,
        name = expression(Delta~"z-score")
      )
  )

  p +
    labs(
      x = NULL,
      y = "IK1 - CON"
    ) +
    theme_minimal(
      base_size = 9
    ) +
    theme(
      panel.grid = element_blank(),
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.y = element_text(
        size = 9
      ),
      axis.text.y = element_text(
        size = 8
      ),
      legend.position = "right",
      plot.margin = margin(
        1,
        3,
        1,
        3
      )
    )
}

p_ctrl <- make_absolute_plot(
  mat_ctrl,
  "CON"
)

p_ik1 <- make_absolute_plot(
  mat_ik1,
  "IK1"
)

p_diff <- make_diff_plot(
  mat_diff
)

p_all <- (
  p_ctrl /
    p_ik1 /
    p_diff
) +
  plot_layout(
    heights = c(
      1,
      1,
      1.08
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7H_CCDC26_contact_panels.pdf"
  ),
  p_all,
  width = 8,
  height = 7.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7H_CCDC26_contact_panels.png"
  ),
  p_all,
  width = 8,
  height = 7.2,
  dpi = 180,
  bg = "white"
)

fwrite(
  matched,
  file.path(
    srcdir,
    "Figure7H_CCDC26_matched_contact_pairs.tsv.gz"
  ),
  sep = "\t"
)

cat("HiChIP input:\n")
cat(hic_file, "\n\n")

cat("Matched matrix pairs genome-wide:\n")
cat(nrow(matched), "\n\n")

cat("Figure window:\n")
cat("chr8:129350000-129750000\n")

cat("\nMatched delta-z summary genome-wide:\n")
print(
  summary(
    matched$delta_z
  )
)

cat("\nOutput:\n")
cat(
  "output/figure7/Figure7H_CCDC26_contact_panels.pdf\n"
)
