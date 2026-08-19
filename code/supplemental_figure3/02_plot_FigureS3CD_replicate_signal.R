#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(chiptsne2)
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(patchwork)
  library(seqsetvis)
  library(SummarizedExperiment)
})

outdir <- "output/supplemental_figure3"
source_dir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

ikaros_peak_file <- "data/supplemental_figure3/derived/ct2_pooled_and_tsne.rds"

erg_con_file <- "data/figure3/motifs/gr_erg_con.rds"
erg_ik1_file <- "data/figure3/motifs/gr_erg_ik1.rds"

ikaros_bw <- c(
  IKAROS_CON_rep1 =
    "data/supplemental_figure3/bigwig/IKAROS_CON_rep1.FE.bw",
  IKAROS_CON_rep2 =
    "data/supplemental_figure3/bigwig/IKAROS_CON_rep2.FE.bw",
  IKAROS_IK1_rep1 =
    "data/supplemental_figure3/bigwig/IKAROS_IK1_rep1.FE.bw",
  IKAROS_IK1_rep2 =
    "data/supplemental_figure3/bigwig/IKAROS_IK1_rep2.FE.bw"
)

erg_bw <- c(
  ERG_CON_rep1 =
    "data/supplemental_figure3/bigwig/ERG_CON_rep1.FE.bw",
  ERG_CON_rep2 =
    "data/supplemental_figure3/bigwig/ERG_CON_rep2.FE.bw",
  ERG_IK1_rep1 =
    "data/supplemental_figure3/bigwig/ERG_IK1_rep1.FE.bw",
  ERG_IK1_rep2 =
    "data/supplemental_figure3/bigwig/ERG_IK1_rep2.FE.bw"
)

missing_bw <- c(
  ikaros_bw[!file.exists(ikaros_bw)],
  erg_bw[!file.exists(erg_bw)]
)

if (length(missing_bw)) {
  stop(
    "Missing bigWigs:\n",
    paste(missing_bw, collapse = "\n")
  )
}

if (!file.exists(ikaros_peak_file)) {
  stop(
    "Missing IKAROS peak object: ",
    ikaros_peak_file
  )
}

if (!file.exists(erg_con_file) || !file.exists(erg_ik1_file)) {
  stop(
    "Missing ERG high-confidence peak objects."
  )
}

ct2_old <- readRDS(ikaros_peak_file)
ikaros_gr <- rowRanges(ct2_old)

if (!"peak_overlap" %in% names(mcols(ikaros_gr))) {
  stop("IKAROS peak object lacks peak_overlap.")
}

mcols(ikaros_gr)$group <- factor(
  as.character(mcols(ikaros_gr)$peak_overlap),
  levels = c(
    "IK1",
    "Ctrl",
    "Ctrl & IK1"
  ),
  labels = c(
    "IK1",
    "CON",
    "Common"
  )
)

if (length(ikaros_gr) != 4362L) {
  stop(
    "Expected 4362 IKAROS peaks; found ",
    length(ikaros_gr)
  )
}

erg_con <- readRDS(erg_con_file)
erg_ik1 <- readRDS(erg_ik1_file)

erg_union <- reduce(
  c(
    erg_con,
    erg_ik1
  )
)

if (length(erg_union) != 2245L) {
  stop(
    "Expected 2245 union ERG peaks; found ",
    length(erg_union),
    ". Verify the ERG high-confidence inputs."
  )
}

fetch_matrix <- function(
    bw_files,
    peaks,
    flank = 5000,
    bin_size = 50
) {
  centers <- resize(
    peaks,
    width = 1,
    fix = "center"
  )

  qgr <- resize(
    centers,
    width = flank * 2,
    fix = "center"
  )

  x <- ssvFetchBigwig(
    file_paths = bw_files,
    qgr = qgr,
    return_data.table = TRUE,
    win_size = bin_size
  )

  setDT(x)

  x[, sample := as.character(sample)]

  if (!"id" %in% names(x)) {
    candidate <- intersect(
      c(
        "unique_id",
        "query_id",
        "region_id",
        "qgr_id"
      ),
      names(x)
    )

    if (!length(candidate)) {
      stop(
        "Could not identify region-ID column in ssvFetchBigwig output. Columns: ",
        paste(names(x), collapse = ", ")
      )
    }

    setnames(
      x,
      candidate[1],
      "id"
    )
  }

  x[
    ,
    position := seq(
      -flank + bin_size / 2,
      flank - bin_size / 2,
      length.out = .N
    ),
    by = .(sample, id)
  ]

  x[]
}

ikaros_dt <- fetch_matrix(
  ikaros_bw,
  ikaros_gr,
  flank = 5000,
  bin_size = 50
)

erg_dt <- fetch_matrix(
  erg_bw,
  erg_union,
  flank = 5000,
  bin_size = 50
)

ikaros_dt[, id := as.character(id)]
erg_dt[, id := as.character(id)]

ikaros_groups <- data.table(
  id = as.character(
    seq_along(ikaros_gr)
  ),
  group = as.character(
    mcols(ikaros_gr)$group
  )
)

ikaros_dt <- merge(
  ikaros_dt,
  ikaros_groups,
  by = "id",
  all.x = TRUE
)

sample_order_ikaros <- names(ikaros_bw)
sample_order_erg <- names(erg_bw)

ikaros_dt[
  ,
  sample := factor(
    sample,
    levels = sample_order_ikaros
  )
]

erg_dt[
  ,
  sample := factor(
    sample,
    levels = sample_order_erg
  )
]

group_order <- c(
  "IK1",
  "CON",
  "Common"
)

ikaros_dt[
  ,
  group := factor(
    group,
    levels = group_order
  )
]

group_sizes <- table(
  factor(
    as.character(
      mcols(ikaros_gr)$group
    ),
    levels = group_order
  )
)

order_within_group <- function(dt) {
  score <- dt[
    abs(position) <= 250,
    .(
      center_signal = mean(
        y,
        na.rm = TRUE
      )
    ),
    by = .(id, group)
  ]

  setorder(
    score,
    group,
    -center_signal
  )

  score[
    ,
    row_order := seq_len(.N),
    by = group
  ]

  merge(
    dt,
    score[
      ,
      .(
        id,
        group,
        row_order
      )
    ],
    by = c(
      "id",
      "group"
    ),
    all.x = TRUE
  )
}

ikaros_heat_dt <- order_within_group(
  ikaros_dt
)

erg_score <- erg_dt[
  abs(position) <= 250,
  .(
    center_signal = mean(
      y,
      na.rm = TRUE
    )
  ),
  by = id
]

setorder(
  erg_score,
  -center_signal
)

erg_score[
  ,
  row_order := seq_len(.N)
]

erg_heat_dt <- merge(
  erg_dt,
  erg_score[
    ,
    .(
      id,
      row_order
    )
  ],
  by = "id",
  all.x = TRUE
)

ikaros_colors <- c(
  IKAROS_CON_rep1 = "#9ECAE1",
  IKAROS_CON_rep2 = "#6BAED6",
  IKAROS_IK1_rep1 = "#3182BD",
  IKAROS_IK1_rep2 = "#08519C"
)

erg_colors <- c(
  ERG_CON_rep1 = "#F4A582",
  ERG_CON_rep2 = "#D6604D",
  ERG_IK1_rep1 = "#B2182B",
  ERG_IK1_rep2 = "#67001F"
)

heat_colors <- c(
  "#577AB2",
  "#FFFFE0",
  "#BC412B"
)

make_heatmap <- function(
    dt,
    sample_levels,
    limits,
    group_var = NULL
) {
  if (is.null(group_var)) {
    p <- ggplot(
      dt,
      aes(
        x = position,
        y = row_order,
        fill = y
      )
    ) +
      geom_raster() +
      facet_grid(
        . ~ sample,
        scales = "free_x",
        space = "free_x"
      )
  } else {
    p <- ggplot(
      dt,
      aes(
        x = position,
        y = row_order,
        fill = y
      )
    ) +
      geom_raster() +
      facet_grid(
        group ~ sample,
        scales = "free",
        space = "free_y"
      )
  }

  p +
    scale_fill_gradientn(
      colours = heat_colors,
      limits = limits,
      oob = scales::squish,
      name = "signal"
    ) +
    scale_x_continuous(
      breaks = c(
        -5000,
        0,
        5000
      )
    ) +
    scale_y_reverse(
      expand = c(
        0,
        0
      )
    ) +
    labs(
      x = "position",
      y = NULL
    ) +
    theme_classic(
      base_size = 9
    ) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(
        angle = 90,
        hjust = 0.5,
        vjust = 0.5
      ),
      strip.background = element_blank(),
      strip.text = element_text(
        size = 9
      ),
      panel.spacing.x = unit(
        1.5,
        "mm"
      ),
      panel.spacing.y = unit(
        0,
        "mm"
      ),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.8
      ),
      legend.position = "bottom"
    )
}

ikaros_heatmap <- make_heatmap(
  ikaros_heat_dt,
  sample_order_ikaros,
  limits = c(
    0,
    30
  ),
  group_var = "group"
)

erg_heatmap <- make_heatmap(
  erg_heat_dt,
  sample_order_erg,
  limits = c(
    0,
    50
  )
)

ikaros_profile <- ikaros_dt[
  ,
  .(
    signal = mean(
      y,
      na.rm = TRUE
    )
  ),
  by = .(
    group,
    sample,
    position
  )
]

erg_profile <- erg_dt[
  ,
  .(
    signal = mean(
      y,
      na.rm = TRUE
    )
  ),
  by = .(
    sample,
    position
  )
]

p_ikaros_profile <- ggplot(
  ikaros_profile,
  aes(
    x = position,
    y = signal,
    color = sample
  )
) +
  geom_line(
    linewidth = 0.9
  ) +
  facet_grid(
    group ~ .
  ) +
  scale_color_manual(
    values = ikaros_colors
  ) +
  scale_x_continuous(
    limits = c(
      -5000,
      5000
    ),
    breaks = c(
      -5000,
      0,
      5000
    )
  ) +
  labs(
    x = "Distance from peak center (bp)",
    y = "Normalized read pileup",
    color = NULL
  ) +
  theme_classic(
    base_size = 10
  ) +
  theme(
    strip.background = element_blank(),
    strip.text.y = element_text(
      face = "bold"
    ),
    legend.position = "bottom"
  )

p_erg_profile <- ggplot(
  erg_profile,
  aes(
    x = position,
    y = signal,
    color = sample
  )
) +
  geom_line(
    linewidth = 0.9
  ) +
  scale_color_manual(
    values = erg_colors
  ) +
  scale_x_continuous(
    limits = c(
      -5000,
      5000
    ),
    breaks = c(
      -5000,
      -2500,
      0,
      2500,
      5000
    )
  ) +
  labs(
    x = "Distance from peak center (bp)",
    y = "Normalized read pileup",
    color = NULL
  ) +
  theme_classic(
    base_size = 10
  ) +
  theme(
    legend.position = "bottom"
  )

panel_c <- wrap_plots(
  ikaros_heatmap,
  p_ikaros_profile,
  ncol = 2,
  widths = c(
    1.7,
    1
  )
)

panel_d <- wrap_plots(
  erg_heatmap,
  p_erg_profile,
  ncol = 2,
  widths = c(
    1.7,
    1
  )
)

ggsave(
  file.path(
    outdir,
    "FigureS3C_IKAROS_replicate_signal.pdf"
  ),
  panel_c,
  width = 8.0,
  height = 5.5,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "FigureS3C_IKAROS_replicate_signal.png"
  ),
  panel_c,
  width = 8.0,
  height = 5.5,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(
    outdir,
    "FigureS3D_ERG_replicate_signal.pdf"
  ),
  panel_d,
  width = 8.0,
  height = 5.5,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "FigureS3D_ERG_replicate_signal.png"
  ),
  panel_d,
  width = 8.0,
  height = 5.5,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat(
  "IKAROS peaks:",
  length(ikaros_gr),
  "\n"
)

cat(
  "IKAROS groups:\n"
)

print(
  group_sizes
)

cat(
  "ERG union peaks:",
  length(erg_union),
  "\n"
)
