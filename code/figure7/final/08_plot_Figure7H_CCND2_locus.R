suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(dthic)
  library(ggplot2)
  library(patchwork)
  library(IKdata)
})

region_chr <- "chr12"
broad_start <- 4050000L
broad_end <- 4500000L
zoom_start <- 4100000L
zoom_end <- 4500000L
bin_width <- 250L

domain_file <- paste0(
  "output/figure7/source_data/",
  "Figure7G_differential_regions_ranked.tsv"
)

membership_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_differential_interaction_region_membership_20kb.tsv"
)

h3_down_file <- "data/figure6/regions/H3K27ac_down_centered.bed"
h3_up_file <- "data/figure6/regions/H3K27ac_up_centered.bed"

hic_file <- "data/derived/figure6/hic_mats_pooled.10kb.Rds"

bw <- list(
  H3K27ac_CON = "data/figure7/tracks/H3K27ac_CON.rpkm.bw",
  H3K27ac_IK1 = "data/figure7/tracks/H3K27ac_IK1.rpkm.bw",

  H3K27me3_CON = "data/figure7/tracks/histone_marks/H3K27me3_CON.rpkm.bw",
  H3K27me3_IK1 = "data/figure7/tracks/histone_marks/H3K27me3_IK1.rpkm.bw",

  H3K4me1_CON = "data/figure7/tracks/histone_marks/H3K4me1_CON.bw",
  H3K4me1_IK1 = "data/figure7/tracks/histone_marks/H3K4me1_IK1.bw",

  H3K4me3_CON = "data/figure7/tracks/histone_marks/H3K4me3_CON.bw",
  H3K4me3_IK1 = "data/figure7/tracks/histone_marks/H3K4me3_IK1.bw",

  H3K9me3_CON = "data/figure7/tracks/histone_marks/H3K9me3_CON.bw",
  H3K9me3_IK1 = "data/figure7/tracks/histone_marks/H3K9me3_IK1.bw",

  CTCF_CON_1 = "data/figure7/tracks/CTCF_CON_rep1.FE.bw",
  CTCF_CON_2 = "data/figure7/tracks/CTCF_CON_rep2.FE.bw",
  CTCF_IK1_1 = "data/figure7/tracks/CTCF_IK1_rep1.FE.bw",
  CTCF_IK1_2 = "data/figure7/tracks/CTCF_IK1_rep2.FE.bw",

  IKAROS_CON_1 = "data/supplemental_figure4/bigwig/IKAROS_CON_rep1.FE.bw",
  IKAROS_CON_2 = "data/supplemental_figure4/bigwig/IKAROS_CON_rep2.FE.bw",
  IKAROS_IK1_1 = "data/supplemental_figure4/bigwig/IKAROS_IK1_rep1.FE.bw",
  IKAROS_IK1_2 = "data/supplemental_figure4/bigwig/IKAROS_IK1_rep2.FE.bw",

  ERG_CON_1 = "data/supplemental_figure4/bigwig/ERG_CON_rep1.FE.bw",
  ERG_CON_2 = "data/supplemental_figure4/bigwig/ERG_CON_rep2.FE.bw",
  ERG_IK1_1 = "data/supplemental_figure4/bigwig/ERG_IK1_rep1.FE.bw",
  ERG_IK1_2 = "data/supplemental_figure4/bigwig/ERG_IK1_rep2.FE.bw",

  ATAC_CON = "data/figure3/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw",
  ATAC_IK1 = "data/figure3/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw"
)

inputs <- c(
  domain_file,
  membership_file,
  h3_down_file,
  h3_up_file,
  hic_file,
  unlist(bw)
)

missing <- inputs[!file.exists(inputs)]

if (length(missing)) {
  stop(
    "Missing inputs:\n",
    paste(missing, collapse = "\n")
  )
}

domains <- fread(domain_file)

ccnd2_domains <- domains[
  chr == region_chr &
    domain_end >= broad_start &
    domain_start <= broad_end
][order(domain_start)]

if (!nrow(ccnd2_domains)) {
  stop("No systematic differential regions found in CCND2 window")
}

diff_dt <- readRDS(
  "data/figure7/Figure7B_HiChIP_differential_loops.rds"
) |>
  as.data.table()

diff_dt[
  ,
  `:=`(
    loop_id = paste0(
      chr1, ":", start1, "-", end1,
      "__",
      chr2, ":", start2, "-", end2
    ),
    x1 = (start1 + end1) / 2,
    x2 = (start2 + end2) / 2,
    span_bp = abs(
      (start2 + end2) / 2 -
      (start1 + end1) / 2
    ),
    direction = fifelse(
      logFC > 0,
      "Gain",
      "Loss"
    )
  )
]

ccnd2_tss <- 4273762
ccnd2_window <- 5e4

loops <- diff_dt[
  chr1 == region_chr &
    chr2 == region_chr &
    x1 >= broad_start &
    x2 <= broad_end &
    PValue < 0.05 &
    abs(logFC) > 1 &
    (
      abs(x1 - ccnd2_tss) < ccnd2_window |
      abs(x2 - ccnd2_tss) < ccnd2_window
    )
][order(PValue, -span_bp)]

if (!nrow(loops)) {
  stop("No CCND2-centered differential loops found")
}

hic <- readRDS(hic_file)

mat_ctrl <- hic$CTRL_pooled
mat_ik1 <- hic$IK1_pooled

ctrl <- as.data.table(mat_ctrl@hic_2d)[
  ,
  .(i, j, val_ctrl = val)
]

ik1 <- as.data.table(mat_ik1@hic_2d)[
  ,
  .(i, j, val_ik1 = val)
]

matched <- merge(
  ctrl,
  ik1,
  by = c("i", "j"),
  all = FALSE
)

matched[
  ,
  val := val_ik1 - val_ctrl
]

mat_diff <- mat_ik1
mat_diff@hic_2d <- matched[, .(i, j, val)]

make_heatmap <- function(start_bp, end_bp, title) {
  qgr <- GRanges(
    region_chr,
    IRanges(start_bp, end_bp)
  )

  p <- suppressMessages(
    dthic::add_matrix_plot(
      mat_diff,
      qgr = qgr,
      max_dist = width(qgr),
      fill_limits = c(-2, 2),
      show_insulation_range = FALSE,
      show_min = FALSE
    )
  )

  if (length(p$layers)) {
    p$layers[[1]]$aes_params$colour <- NA
  }

  p <- suppressMessages(
    p +
      scale_fill_gradient2(
        low = "#2166ac",
        mid = "white",
        high = "#b2182b",
        midpoint = 0,
        limits = c(-2, 2),
        name = expression(Delta~"z-score")
      )
  )

  p +
    labs(
      x = NULL,
      y = "IK1 - CON",
      title = title
    ) +
    theme_minimal(base_size = 8.5) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(
        size = 9,
        face = "bold"
      ),
      axis.text = element_text(size = 7),
      axis.title.y = element_text(size = 7),
      legend.position = "right",
      plot.margin = margin(2, 4, 1, 4)
    )
}

p_heat_broad <- make_heatmap(
  broad_start,
  broad_end,
  "CCND2 locus: chr12:4.05–4.50 Mb"
)

p_heat_zoom <- make_heatmap(
  zoom_start,
  zoom_end,
  "CCND2 locus: chr12:4.10–4.50 Mb"
)

make_bins <- function(start_bp, end_bp) {
  s <- seq(
    start_bp,
    end_bp,
    by = bin_width
  )

  GRanges(
    region_chr,
    IRanges(
      start = s,
      end = pmin(
        s + bin_width - 1L,
        end_bp
      )
    )
  )
}

bin_bw <- function(path, start_bp, end_bp) {
  qgr <- GRanges(
    region_chr,
    IRanges(start_bp, end_bp)
  )

  bins <- make_bins(
    start_bp,
    end_bp
  )

  gr <- import(
    path,
    which = qgr
  )

  out <- data.table(
    start = start(bins),
    end = end(bins),
    score = 0
  )

  if (!length(gr)) {
    return(out)
  }

  hits <- findOverlaps(
    bins,
    gr,
    ignore.strand = TRUE
  )

  if (!length(hits)) {
    return(out)
  }

  q <- queryHits(hits)
  s <- subjectHits(hits)

  ov_start <- pmax(
    start(bins)[q],
    start(gr)[s]
  )

  ov_end <- pmin(
    end(bins)[q],
    end(gr)[s]
  )

  weight <- pmax(
    0,
    ov_end - ov_start + 1
  )

  z <- data.table(
    bin = q,
    score = as.numeric(
      mcols(gr)$score[s]
    ),
    weight = weight
  )

  z <- z[
    is.finite(score) &
      weight > 0,
    .(
      score = sum(score * weight) /
        sum(weight)
    ),
    by = bin
  ]

  out[z$bin, score := z$score]
  out
}

average_bw <- function(
  path1,
  path2,
  start_bp,
  end_bp
) {
  x1 <- bin_bw(
    path1,
    start_bp,
    end_bp
  )

  x2 <- bin_bw(
    path2,
    start_bp,
    end_bp
  )

  data.table(
    start = x1$start,
    end = x1$end,
    score = rowMeans(
      cbind(
        x1$score,
        x2$score
      ),
      na.rm = TRUE
    )
  )
}

xscale <- scale_x_continuous(
  limits = c(
    zoom_start,
    zoom_end
  ),
  expand = c(0, 0),
  breaks = seq(
    zoom_start,
    zoom_end,
    by = 100000
  ),
  labels = function(x) {
    sprintf("%.2f", x / 1e6)
  }
)

signal_plot <- function(
  dt,
  label,
  ymax,
  fill_colour
) {
  dt <- copy(dt)[
    is.finite(score)
  ]

  dt[
    ,
    score_plot := frollmean(
      score,
      n = 3,
      align = "center",
      fill = NA_real_
    )
  ]

  dt[
    is.na(score_plot),
    score_plot := score
  ]

  ggplot(
    dt,
    aes(
      x = (start + end) / 2,
      y = pmin(score_plot, ymax)
    )
  ) +
    geom_area(
      linewidth = 0,
      fill = fill_colour
    ) +
    xscale +
    scale_y_continuous(
      limits = c(0, ymax),
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = label
    ) +
    theme_classic(base_size = 8) +
    theme(
      axis.title.y = element_text(
        size = 7,
        angle = 90,
        margin = margin(r = 4)
      ),
      axis.text.y = element_text(size = 6),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank(),
      plot.margin = margin(0.5, 4, 0.5, 4)
    )
}


overlay_signal_plot <- function(
  con_dt,
  ik1_dt,
  label,
  ymax,
  con_colour,
  ik1_colour
) {
  con_dt <- copy(con_dt)[
    is.finite(score)
  ]

  ik1_dt <- copy(ik1_dt)[
    is.finite(score)
  ]

  con_dt[
    ,
    score_plot := frollmean(
      score,
      n = 3,
      align = "center",
      fill = NA_real_
    )
  ]

  ik1_dt[
    ,
    score_plot := frollmean(
      score,
      n = 3,
      align = "center",
      fill = NA_real_
    )
  ]

  con_dt[
    is.na(score_plot),
    score_plot := score
  ]

  ik1_dt[
    is.na(score_plot),
    score_plot := score
  ]

  ggplot() +
    geom_area(
      data = con_dt,
      aes(
        x = (start + end) / 2,
        y = pmin(score_plot, ymax)
      ),
      fill = con_colour,
      alpha = 0.28,
      linewidth = 0
    ) +
    geom_line(
      data = con_dt,
      aes(
        x = (start + end) / 2,
        y = pmin(score_plot, ymax)
      ),
      color = con_colour,
      linewidth = 0.28
    ) +
    geom_area(
      data = ik1_dt,
      aes(
        x = (start + end) / 2,
        y = pmin(score_plot, ymax)
      ),
      fill = ik1_colour,
      alpha = 0.24,
      linewidth = 0
    ) +
    geom_line(
      data = ik1_dt,
      aes(
        x = (start + end) / 2,
        y = pmin(score_plot, ymax)
      ),
      color = ik1_colour,
      linewidth = 0.38
    ) +
    xscale +
    scale_y_continuous(
      limits = c(0, ymax),
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = label
    ) +
    theme_classic(
      base_size = 8
    ) +
    theme(
      axis.title.y = element_text(
        size = 7,
        angle = 90,
        margin = margin(r = 4)
      ),
      axis.text.y = element_text(
        size = 6
      ),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank(),
      plot.margin = margin(
        0.5,
        4,
        0.5,
        4
      )
    )
}

arc_points <- rbindlist(
  lapply(
    seq_len(nrow(loops)),
    function(i) {
      a <- min(
        loops$x1[i],
        loops$x2[i]
      )

      b <- max(
        loops$x1[i],
        loops$x2[i]
      )

      theta <- seq(
        0,
        pi,
        length.out = 100
      )

      data.table(
        loop_id = loops$loop_id[i],
        direction = loops$direction[i],
        x = (a + b) / 2 +
          (b - a) / 2 * cos(theta),
        y = (b - a) / 2 * sin(theta)
      )
    }
  )
)

arc_points[
  ,
  `:=`(
    arc_alpha = fifelse(
      direction == "Loss",
      1.0,
      0.40
    ),
    arc_linewidth = fifelse(
      direction == "Loss",
      1.0,
      0.55
    )
  )
]

p_loops <- ggplot(
  arc_points,
  aes(
    x = x,
    y = y,
    group = loop_id,
    colour = direction
  )
) +
  geom_line(
    aes(
      alpha = arc_alpha,
      linewidth = arc_linewidth
    )
  ) +
  scale_alpha_identity() +
  scale_linewidth_identity() +
  scale_colour_manual(
    values = c(
      Loss = "#2166ac",
      Gain = "#b2182b"
    ),
    guide = "none"
  ) +
  xscale +
  labs(
    x = NULL,
    y = "Differential\nloops"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title.y = element_text(
      size = 7,
      margin = margin(r = 4)
    ),
    plot.margin = margin(0, 4, 0, 4)
  )

read_h3 <- function(path, feature) {
  x <- fread(
    path,
    header = FALSE
  )

  setnames(
    x,
    1:3,
    c(
      "seqnames",
      "start",
      "end"
    )
  )

  x[
    seqnames %chin% region_chr &
      end >= zoom_start &
      start <= zoom_end,
    .(
      start = pmax(start, zoom_start),
      end = pmin(end, zoom_end),
      feature = feature
    )
  ]
}

h3_diff <- rbind(
  read_h3(
    h3_down_file,
    "down"
  ),
  read_h3(
    h3_up_file,
    "up"
  )
)

h3_diff[
  ,
  `:=`(
    center = (start + end) / 2,
    y = fifelse(
      feature == "down",
      1,
      2
    )
  )
]

h3_diff[
  ,
  display_start := pmax(
    center - 1500,
    zoom_start
  )
]

h3_diff[
  ,
  display_end := pmin(
    center + 1500,
    zoom_end
  )
]

p_h3_diff <- ggplot(
  h3_diff
) +
  geom_rect(
    aes(
      xmin = display_start,
      xmax = display_end,
      ymin = y - 0.3,
      ymax = y + 0.3,
      fill = feature
    )
  ) +
  scale_fill_manual(
    values = c(
      down = "#2166ac",
      up = "#b2182b"
    ),
    guide = "none"
  ) +
  xscale +
  scale_y_continuous(
    breaks = c(1, 2),
    labels = c(
      "H3K27ac down",
      "H3K27ac up"
    ),
    limits = c(0.5, 2.5),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.text.y = element_text(size = 7),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    plot.margin = margin(0, 4, 0, 4)
  )

h3_con <- bin_bw(
  bw$H3K27ac_CON,
  zoom_start,
  zoom_end
)

h3_ik1 <- bin_bw(
  bw$H3K27ac_IK1,
  zoom_start,
  zoom_end
)

h3k27me3_con <- bin_bw(
  bw$H3K27me3_CON,
  broad_start,
  broad_end
)

h3k27me3_ik1 <- bin_bw(
  bw$H3K27me3_IK1,
  broad_start,
  broad_end
)

h3k4me1_con <- bin_bw(
  bw$H3K4me1_CON,
  broad_start,
  broad_end
)

h3k4me1_ik1 <- bin_bw(
  bw$H3K4me1_IK1,
  broad_start,
  broad_end
)

h3k4me3_con <- bin_bw(
  bw$H3K4me3_CON,
  broad_start,
  broad_end
)

h3k4me3_ik1 <- bin_bw(
  bw$H3K4me3_IK1,
  broad_start,
  broad_end
)

h3k9me3_con <- bin_bw(
  bw$H3K9me3_CON,
  broad_start,
  broad_end
)

h3k9me3_ik1 <- bin_bw(
  bw$H3K9me3_IK1,
  broad_start,
  broad_end
)

ikaros_con <- average_bw(
  bw$IKAROS_CON_1,
  bw$IKAROS_CON_2,
  zoom_start,
  zoom_end
)

ikaros_ik1 <- average_bw(
  bw$IKAROS_IK1_1,
  bw$IKAROS_IK1_2,
  zoom_start,
  zoom_end
)

erg_con <- average_bw(
  bw$ERG_CON_1,
  bw$ERG_CON_2,
  zoom_start,
  zoom_end
)

erg_ik1 <- average_bw(
  bw$ERG_IK1_1,
  bw$ERG_IK1_2,
  zoom_start,
  zoom_end
)

ctcf_con <- average_bw(
  bw$CTCF_CON_1,
  bw$CTCF_CON_2,
  zoom_start,
  zoom_end
)

ctcf_ik1 <- average_bw(
  bw$CTCF_IK1_1,
  bw$CTCF_IK1_2,
  zoom_start,
  zoom_end
)

atac_con <- bin_bw(
  bw$ATAC_CON,
  zoom_start,
  zoom_end
)

atac_ik1 <- bin_bw(
  bw$ATAC_IK1,
  zoom_start,
  zoom_end
)

atac_ymax <- max(
  c(
    atac_con$score,
    atac_ik1$score
  ),
  na.rm = TRUE
)

p_h3 <- overlay_signal_plot(
  h3_con,
  h3_ik1,
  "H3K27ac",
  180,
  "#efb4a2",
  "#b2182b"
)

h3k27me3_ymax <- max(
  c(
    h3k27me3_con$score,
    h3k27me3_ik1$score
  ),
  na.rm = TRUE
)

h3k4me1_ymax <- max(
  c(
    h3k4me1_con$score,
    h3k4me1_ik1$score
  ),
  na.rm = TRUE
)

h3k4me3_ymax <- max(
  c(
    h3k4me3_con$score,
    h3k4me3_ik1$score
  ),
  na.rm = TRUE
)

h3k9me3_ymax <- max(
  c(
    h3k9me3_con$score,
    h3k9me3_ik1$score
  ),
  na.rm = TRUE
)

p_h3k27me3 <- overlay_signal_plot(
  h3k27me3_con,
  h3k27me3_ik1,
  "H3K27me3",
  h3k27me3_ymax,
  "#d9d9d9",
  "#636363"
)

p_h3k4me1 <- overlay_signal_plot(
  h3k4me1_con,
  h3k4me1_ik1,
  "H3K4me1",
  h3k4me1_ymax,
  "#fee6ce",
  "#e6550d"
)

p_h3k4me3 <- overlay_signal_plot(
  h3k4me3_con,
  h3k4me3_ik1,
  "H3K4me3",
  h3k4me3_ymax,
  "#c7e9c0",
  "#238b45"
)

p_h3k9me3 <- overlay_signal_plot(
  h3k9me3_con,
  h3k9me3_ik1,
  "H3K9me3",
  h3k9me3_ymax,
  "#d9d9d9",
  "#525252"
)

p_ikaros <- overlay_signal_plot(
  ikaros_con,
  ikaros_ik1,
  "IKAROS",
  25,
  "#9ecae1",
  "#2166ac"
)

p_erg <- overlay_signal_plot(
  erg_con,
  erg_ik1,
  "ERG",
  25,
  "#f4a3a8",
  "#d95f0e"
)

p_ctcf <- overlay_signal_plot(
  ctcf_con,
  ctcf_ik1,
  "CTCF",
  40,
  "#bdbdbd",
  "#4d4d4d"
)

p_atac <- overlay_signal_plot(
  atac_con,
  atac_ik1,
  "ATAC-seq",
  atac_ymax,
  "#bcbddc",
  "#54278f"
)

ex <- IKdata::rna.reference(
  feature.type = "exon"
)

ex <- ex[
  as.character(seqnames(ex)) == region_chr &
    end(ex) >= broad_start &
    start(ex) <= broad_end
]

gene_dt <- as.data.table(
  as.data.frame(ex)
)[
  !is.na(gene_name)
]

gene_span <- gene_dt[
  ,
  .(
    gene_start = max(
      min(start),
      broad_start
    ),
    gene_end = min(
      max(end),
      broad_end
    )
  ),
  by = gene_name
][
  gene_end >= gene_start
][
  order(gene_start)
]

gene_span[
  ,
  highlight := gene_name %chin%
    c(
      "CCND2",
      "CCND2-AS1"
    )
]

gene_span[
  ,
  y := seq_len(.N)
]

labels <- gene_span[
  highlight == TRUE |
    gene_name %chin%
      c(
        "FGF6",
        "FGF23"
      )
]

p_gene <- ggplot(
  gene_span
) +
  annotate(
    "segment",
    x = zoom_start,
    xend = zoom_end,
    y = 0.62,
    yend = 0.62,
    linewidth = 1.2,
    color = "grey35"
  ) +
  annotate(
    "text",
    x = (zoom_start + zoom_end) / 2,
    y = 0.72,
    label = "zoom below",
    size = 2.5,
    color = "grey30"
  ) +
  geom_segment(
    aes(
      x = gene_start,
      xend = gene_end,
      y = y,
      yend = y,
      linewidth = highlight
    )
  ) +
  scale_linewidth_manual(
    values = c(
      `FALSE` = 0.25,
      `TRUE` = 0.8
    ),
    guide = "none"
  ) +
  geom_text(
    data = labels,
    aes(
      x = (
        gene_start +
          gene_end
      ) / 2,
      y = y + 0.35,
      label = gene_name
    ),
    fontface = "bold.italic",
    size = 2.8
  ) +
  scale_x_continuous(
    limits = c(
      broad_start,
      broad_end
    ),
    expand = c(0, 0),
    labels = function(x) {
      sprintf("%.2f", x / 1e6)
    }
  ) +
  scale_y_continuous(
    limits = c(
      0.5,
      max(gene_span$y) + 0.8
    )
  ) +
  labs(
    x = "chr12 position (Mb)",
    y = "Genes"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.title.y = element_text(size = 7),
    axis.text.x = element_text(size = 7)
  )


gene_span_zoom <- gene_dt[
  end >= zoom_start &
  start <= zoom_end,
  .(
    gene_start = max(min(start), zoom_start),
    gene_end = min(max(end), zoom_end)
  ),
  by = gene_name
][
  gene_end >= gene_start
][
  order(gene_start)
]

gene_span_zoom[
  ,
  highlight := gene_name %chin%
    c(
      "CCND2",
      "CCND2-AS1"
    )
]

gene_span_zoom[
  ,
  y := seq_len(.N)
]

labels_zoom <- gene_span_zoom[
  highlight == TRUE |
    gene_name %chin%
      c(
        "FGF6",
        "FGF23"
      )
]

zoom_exons <- gene_dt[
  end >= zoom_start &
  start <= zoom_end &
  gene_name %chin% gene_span_zoom$gene_name
][
  ,
  `:=`(
    exon_start = pmax(start, zoom_start),
    exon_end = pmin(end, zoom_end)
  )
]

zoom_exons <- merge(
  zoom_exons,
  gene_span_zoom[, .(gene_name, y)],
  by = "gene_name",
  all.x = TRUE
)

gene_strand_zoom <- gene_dt[
  end >= zoom_start &
  start <= zoom_end,
  .(
    strand = as.character(strand[1])
  ),
  by = gene_name
]

gene_span_zoom <- merge(
  gene_span_zoom,
  gene_strand_zoom,
  by = "gene_name",
  all.x = TRUE
)

gene_span_zoom[
  ,
  arrow_x := fifelse(
    strand == "-",
    gene_start,
    gene_end
  )
]

gene_span_zoom[
  ,
  arrow_xend := fifelse(
    strand == "-",
    pmin(gene_start + 8000, gene_end),
    pmax(gene_end - 8000, gene_start)
  )
]

p_gene_zoom <- ggplot() +
  geom_segment(
    data = gene_span_zoom,
    aes(
      x = gene_start,
      xend = gene_end,
      y = y,
      yend = y,
      linewidth = highlight
    ),
    color = "black"
  ) +
  geom_rect(
    data = zoom_exons,
    aes(
      xmin = exon_start,
      xmax = exon_end,
      ymin = y - 0.13,
      ymax = y + 0.13
    ),
    fill = "black",
    color = "black",
    linewidth = 0.15
  ) +
  geom_segment(
    data = gene_span_zoom,
    aes(
      x = arrow_xend,
      xend = arrow_x,
      y = y,
      yend = y
    ),
    arrow = arrow(
      length = unit(1.6, "mm"),
      type = "closed"
    ),
    linewidth = 0.35,
    color = "black"
  ) +
  scale_linewidth_manual(
    values = c(
      `FALSE` = 0.25,
      `TRUE` = 0.8
    ),
    guide = "none"
  ) +
  geom_text(
    data = labels_zoom,
    aes(
      x = (gene_start + gene_end) / 2,
      y = y + 0.42,
      label = gene_name
    ),
    fontface = "bold.italic",
    size = 2.6
  ) +
  scale_x_continuous(
    limits = c(
      zoom_start,
      zoom_end
    ),
    expand = c(0, 0),
    labels = function(x) {
      sprintf("%.2f", x / 1e6)
    }
  ) +
  scale_y_continuous(
    limits = c(
      0.5,
      max(gene_span_zoom$y) + 0.9
    )
  ) +
  labs(
    x = NULL,
    y = "Genes"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.title.y = element_text(size = 7),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank()
  )

p <- (
  p_heat_zoom /
  p_gene_zoom /
  p_loops /
  p_h3_diff /
  p_h3 /
  p_h3k27me3 /
  p_h3k4me1 /
  p_h3k4me3 /
  p_h3k9me3 /
  p_ikaros /
  p_erg /
  p_ctcf /
  p_atac
) +
  plot_layout(
    heights = c(
      1.35,
      0.60,
      0.90,
      0.35,
      0.55,
      0.55,
      0.55,
      0.55,
      0.55,
      0.55,
      0.55,
      0.55,
      0.65,
      0.65
    )
  ) +
  plot_annotation(
    title = "CCND2 differential interaction locus"
  )

dir.create(
  "output/figure7/final",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "output/figure7/final/source_data",
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  paste0(
    "output/figure7/final/",
    "Figure7H_CCND2_differential_locus.pdf"
  ),
  p,
  width = 8.5,
  height = 12,
  device = cairo_pdf
)

ggsave(
  paste0(
    "output/figure7/final/",
    "Figure7H_CCND2_differential_locus.png"
  ),
  p,
  width = 8.5,
  height = 12,
  dpi = 220,
  bg = "white"
)

fwrite(
  ccnd2_domains,
  paste0(
    "output/figure7/final/source_data/",
    "Figure7H_CCND2_domains.tsv"
  ),
  sep = "\t"
)

fwrite(
  loops,
  paste0(
    "output/figure7/final/source_data/",
    "Figure7H_CCND2_differential_loops.tsv"
  ),
  sep = "\t"
)

fwrite(
  gene_span,
  paste0(
    "output/figure7/final/source_data/",
    "Figure7H_CCND2_gene_spans.tsv"
  ),
  sep = "\t"
)

cat("\n=== CCND2 LOCUS ===\n")
print(
  ccnd2_domains[
    ,
    .(
      domain_id,
      domain_start,
      domain_end,
      n_loops,
      n_loss,
      n_gain,
      min_FDR,
      direction_class
    )
  ]
)

cat("\nSignificant loops:", nrow(loops), "\n")

print(
  loops[
    ,
    .N,
    by = direction
  ]
)

cat(
  "\nH3K27ac differential intervals:",
  sum(h3_diff$feature == "down"),
  "down,",
  sum(h3_diff$feature == "up"),
  "up\n"
)

cat(
  "Genes labeled:",
  paste(labels$gene_name, collapse = ", "),
  "\n"
)

cat("Done.\n")
