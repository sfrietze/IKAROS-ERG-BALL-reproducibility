suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(circlize)
  library(readr)
})

project_dir <- normalizePath(".", mustWork = TRUE)

data_dir <- file.path(
  project_dir,
  "data",
  "figure6"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure6"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

selected_marks <- c(
  "H3K27ac",
  "H3K27me3",
  "H3K9me3",
  "H3K4me1",
  "H3K4me3"
)

csaw_list <- IKdata::chipseq.load_csaw_results(
  filter_version = "raw"
)

csaw_dt <- rbindlist(
  csaw_list,
  idcol = "mark"
)

csaw_dt[
  ,
  mark := gsub(
    ".*_(H3K[^_]+|IKAROS|ERG)$",
    "\\1",
    mark
  )
]

csaw_sig <- csaw_dt[
  FDR < 0.05 &
  mark %in% selected_marks &
  direction %in% c("up", "down")
]

mark_levels <- c(
  "H3K27ac",
  "H3K27me3",
  "H3K9me3",
  "H3K4me1",
  "H3K4me3"
)

panelA_dt <- csaw_sig[
  ,
  .N,
  by = .(
    mark,
    direction
  )
]

panelA_dt[
  ,
  mark := factor(
    mark,
    levels = mark_levels
  )
]

panelA_dt[
  ,
  direction := factor(
    direction,
    levels = c(
      "down",
      "up"
    )
  )
]

pA <- ggplot(
  panelA_dt,
  aes(
    x = N,
    y = mark,
    fill = direction
  )
) +
  geom_col(
    position = "stack",
    width = 0.72
  ) +
  scale_y_discrete(
    limits = rev(mark_levels)
  ) +
  scale_fill_manual(
    values = c(
      "up" = "#d73027",
      "down" = "#4575b4"
    ),
    labels = c(
      "down" = "Loss",
      "up" = "Gain"
    )
  ) +
  labs(
    x = "# Differential Regions",
    y = NULL,
    fill = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "bottom",
    axis.text.y = element_text(
      hjust = 1
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure6A_differential_histone_regions.pdf"
  ),
  pA,
  width = 5.5,
  height = 4.5,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure6A_differential_histone_regions.png"
  ),
  pA,
  width = 5.5,
  height = 4.5,
  units = "in",
  dpi = 600
)

write_tsv(
  as.data.frame(panelA_dt),
  file.path(
    source_dir,
    "Figure6A_differential_histone_region_counts.tsv"
  )
)

write_tsv(
  as.data.frame(csaw_sig),
  file.path(
    source_dir,
    "Figure6AB_significant_histone_regions.tsv"
  )
)

gr_erg_con <- readRDS(
  file.path(
    data_dir,
    "gr_erg_con.rds"
  )
)

gr_erg_ik1 <- readRDS(
  file.path(
    data_dir,
    "gr_erg_ik1.rds"
  )
)

gr_erg_common <- readRDS(
  file.path(
    data_dir,
    "gr_erg_common.rds"
  )
)

gr_erg_all <- c(
  gr_erg_con,
  gr_erg_ik1,
  gr_erg_common
)

ikaros_gr <- readRDS(
  file.path(
    data_dir,
    "ikaros_peaks.rds"
  )
)

csaw_gr <- GRanges(
  seqnames = csaw_sig$seqnames,
  ranges = IRanges(
    start = csaw_sig$start,
    end = csaw_sig$end
  )
)

erg_bound <- overlapsAny(
  csaw_gr,
  gr_erg_all
)

ikaros_bound <- overlapsAny(
  csaw_gr,
  ikaros_gr
)

csaw_overlap_dt <- copy(
  csaw_sig
)

csaw_overlap_dt[
  ,
  `:=`(
    ERG_bound = erg_bound,
    IKAROS_bound = ikaros_bound
  )
]

csaw_overlap_dt[
  ,
  binding_group := fcase(
    ERG_bound & IKAROS_bound,
    "ERG+IKAROS",

    ERG_bound,
    "ERG only",

    IKAROS_bound,
    "IKAROS only",

    default = "Unbound"
  )
]

chord_dt <- csaw_overlap_dt[
  ,
  .N,
  by = .(
    mark,
    direction,
    binding_group
  )
]

chord_dt[
  ,
  mark_dir := paste(
    mark,
    direction
  )
]

chord_dt <- chord_dt[
  direction %in% c(
    "up",
    "down"
  )
]

chord_mat <- reshape2::acast(
  chord_dt,
  mark_dir ~ binding_group,
  value.var = "N",
  fill = 0
)

sector_colors <- c(
  "H3K27ac up" = "#d73027",
  "H3K27ac down" = "#313695",

  "H3K27me3 up" = "#1a9641",
  "H3K27me3 down" = "#a6d96a",

  "H3K9me3 up" = "#abd9e9",
  "H3K9me3 down" = "#74add1",

  "H3K4me1 up" = "#fdae61",
  "H3K4me1 down" = "#fee08b",

  "H3K4me3 up" = "#f46d43",
  "H3K4me3 down" = "#fdae61",

  "ERG only" = "#d73027",
  "IKAROS only" = "#4575b4",
  "ERG+IKAROS" = "#7b3294",
  "Unbound" = "lightgrey"
)

link_colors <- matrix(
  NA_character_,
  nrow = nrow(chord_mat),
  ncol = ncol(chord_mat),
  dimnames = dimnames(chord_mat)
)

for (i in rownames(chord_mat)) {

  for (j in colnames(chord_mat)) {

    if (j == "Unbound") {

      link_colors[i, j] <- "#DDDDDD66"

    } else {

      link_colors[i, j] <- sector_colors[j]
    }
  }
}

plot_chord <- function(filename) {

  circos.clear()

  circos.par(
    start.degree = 90,
    gap.degree = 2
  )

  chordDiagram(
    chord_mat,
    grid.col = sector_colors,
    col = link_colors,
    annotationTrack = "grid",
    preAllocateTracks = list(
      track.height = 0.08
    ),
    transparency = 0.4,
    link.sort = TRUE,
    link.decreasing = FALSE,
    directional = 1,
    direction.type = "arrows",
    link.arr.type = "big.arrow"
  )

  circos.trackPlotRegion(
    track.index = 1,
    panel.fun = function(x, y) {

      circos.text(
        CELL_META$xcenter,
        CELL_META$ylim[1],
        CELL_META$sector.index,
        facing = "clockwise",
        niceFacing = TRUE,
        adj = c(0, 0.5),
        cex = 0.6
      )
    },
    bg.border = NA
  )

  circos.clear()
}

pdf(
  file.path(
    outdir,
    "Figure6B_histone_TF_overlap_chord.pdf"
  ),
  width = 7.5,
  height = 7.5
)

plot_chord()

dev.off()

png(
  file.path(
    outdir,
    "Figure6B_histone_TF_overlap_chord.png"
  ),
  width = 7.5,
  height = 7.5,
  units = "in",
  res = 600
)

plot_chord()

dev.off()

write_tsv(
  as.data.frame(chord_dt),
  file.path(
    source_dir,
    "Figure6B_histone_TF_overlap_counts.tsv"
  )
)

write_tsv(
  as.data.frame(csaw_overlap_dt),
  file.path(
    source_dir,
    "Figure6B_histone_TF_overlap_regions.tsv"
  )
)

message(
  "Significant regions: ",
  nrow(csaw_sig)
)

message(
  "Figure 5A written to: ",
  file.path(
    outdir,
    "Figure6A_differential_histone_regions.pdf"
  )
)

message(
  "Figure 5B written to: ",
  file.path(
    outdir,
    "Figure6B_histone_TF_overlap_chord.pdf"
  )
)
