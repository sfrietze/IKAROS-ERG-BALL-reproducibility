suppressPackageStartupMessages({
  library(GenomicRanges)
  library(dthic)
  library(ggplot2)
  library(data.table)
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
  stop(
    "HiChIP pooled z-score matrix not found: ",
    hic_file,
    "\nSet HICHIP_POOLED_Z_RDS to the correct path."
  )
}

outdir <- "output/figure6"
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

dt_ctrl <- as.data.table(mat_ctrl@hic_2d)
dt_ik1 <- as.data.table(mat_ik1@hic_2d)

dt <- merge(
  dt_ik1[, .(i, j, val_ik1 = val)],
  dt_ctrl[, .(i, j, val_ctrl = val)],
  by = c("i", "j"),
  all = FALSE
)

dt[, val := val_ik1 - val_ctrl]

cat("Using matched bin pairs only for IK1 - CON delta-z\n")
cat("Matched pairs:", nrow(dt), "\n")

mat_diff <- mat_ik1
mat_diff@hic_2d <- dt[, .(i, j, val)]

regions <- list(
  broad = GRanges(
    "chr8",
    IRanges(
      start = 127000000,
      end = 130000000
    )
  ),
  ccdc26 = GRanges(
    "chr8",
    IRanges(
      start = 129350000,
      end = 129750000
    )
  )
)

make_diff_plot <- function(qgr, limits) {
  p <- dthic::add_matrix_plot(
    mat_diff,
    qgr = qgr,
    max_dist = width(qgr),
    fill_limits = limits,
    show_insulation_range = FALSE,
    show_min = FALSE
  ) +
    scale_fill_gradient2(
      low = "steelblue",
      mid = "white",
      high = "firebrick",
      midpoint = 0,
      limits = limits,
      name = expression(Delta~"z-score")
    ) +
    scale_x_continuous(
      limits = c(start(qgr), end(qgr)),
      expand = c(0, 0),
      labels = function(x) sprintf("%.2f", x / 1e6)
    ) +
    labs(
      x = NULL,
      y = "IK1 - CON"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 10),
      axis.text = element_text(size = 9),
      axis.ticks = element_line(linewidth = 0.4),
      legend.position = "right",
      panel.border = element_blank()
    )

  if (length(p$layers) > 0) {
    p$layers[[1]]$aes_params$colour <- NA
  }

  p
}

save_layer_data <- function(p, path) {
  b <- ggplot_build(p)

  if (!length(b$data)) {
    stop("No ggplot layer data generated for ", path)
  }

  x <- as.data.table(b$data[[1]])

  fwrite(
    x,
    path,
    sep = "\t"
  )
}

p_broad_4 <- make_diff_plot(
  regions$broad,
  c(-4, 4)
)

p_broad_2 <- make_diff_plot(
  regions$broad,
  c(-2, 2)
)

p_ccdc26_4 <- make_diff_plot(
  regions$ccdc26,
  c(-4, 4)
)

p_ccdc26_2 <- make_diff_plot(
  regions$ccdc26,
  c(-2, 2)
)

ggsave(
  file.path(
    outdir,
    "Figure6H_chr8_127_130Mb_contact_change_zscore_4.pdf"
  ),
  p_broad_4,
  width = 8,
  height = 4,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure6H_chr8_127_130Mb_contact_change_zscore_2.pdf"
  ),
  p_broad_2,
  width = 8,
  height = 4,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure6H_CCDC26_contact_change_zscore_4.pdf"
  ),
  p_ccdc26_4,
  width = 8,
  height = 4,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure6H_CCDC26_contact_change_zscore_2.pdf"
  ),
  p_ccdc26_2,
  width = 8,
  height = 4,
  device = cairo_pdf
)

save_layer_data(
  p_broad_4,
  file.path(
    srcdir,
    "Figure6H_chr8_127_130Mb_contact_change_tiles.tsv"
  )
)

save_layer_data(
  p_ccdc26_4,
  file.path(
    srcdir,
    "Figure6H_CCDC26_contact_change_tiles.tsv"
  )
)

region_dt <- rbindlist(
  lapply(
    names(regions),
    function(nm) {
      g <- regions[[nm]]

      data.table(
        region = nm,
        chr = as.character(seqnames(g)),
        start = start(g),
        end = end(g),
        width = width(g)
      )
    }
  )
)

fwrite(
  region_dt,
  file.path(
    srcdir,
    "Figure6H_contact_map_regions.tsv"
  ),
  sep = "\t"
)

cat("HiChIP input:\n")
cat(hic_file, "\n\n")

cat("Matrix entries:\n")
cat("CTRL:", nrow(dt_ctrl), "\n")
cat("IK1:", nrow(dt_ik1), "\n")
cat("Merged:", nrow(dt), "\n\n")

cat("Regions:\n")
print(region_dt)

cat("\nDone.\n")
