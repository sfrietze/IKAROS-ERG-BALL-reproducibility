suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(dthic)
  library(ggplot2)
  library(patchwork)
  library(IKdata)
})

region_chr <- "chr8"
region_start <- 127000000L
region_end <- 130000000L
region_gr <- GRanges(
  region_chr,
  IRanges(region_start, region_end)
)

bin_width <- 1000L

hic_file <- "data/figure7/hichip/hic_mats_pooled_z.10kb.Rds"

loop_file <- paste0(
  "output/figure7/source_data/",
  "Figure7G_significant_loops_FDR005.tsv"
)

reference_loop_file <- paste0(
  "output/supplemental_figure8/source_data/",
  "SFigure8A_CON_pooled_CCDC26_MYC_reference_loops.tsv"
)

bw <- list(
  H3K27ac_CON =
    "data/figure7/tracks/H3K27ac_CON.rpkm.bw",
  H3K27ac_IK1 =
    "data/figure7/tracks/H3K27ac_IK1.rpkm.bw",

  IKAROS_CON_1 =
    "data/supplemental_figure4/bigwig/IKAROS_CON_rep1.FE.bw",
  IKAROS_CON_2 =
    "data/supplemental_figure4/bigwig/IKAROS_CON_rep2.FE.bw",
  IKAROS_IK1_1 =
    "data/supplemental_figure4/bigwig/IKAROS_IK1_rep1.FE.bw",
  IKAROS_IK1_2 =
    "data/supplemental_figure4/bigwig/IKAROS_IK1_rep2.FE.bw",

  ERG_CON_1 =
    "data/supplemental_figure4/bigwig/ERG_CON_rep1.FE.bw",
  ERG_CON_2 =
    "data/supplemental_figure4/bigwig/ERG_CON_rep2.FE.bw",
  ERG_IK1_1 =
    "data/supplemental_figure4/bigwig/ERG_IK1_rep1.FE.bw",
  ERG_IK1_2 =
    "data/supplemental_figure4/bigwig/ERG_IK1_rep2.FE.bw",

  CTCF_CON_1 =
    "data/figure7/tracks/CTCF_CON_rep1.FE.bw",
  CTCF_CON_2 =
    "data/figure7/tracks/CTCF_CON_rep2.FE.bw",
  CTCF_IK1_1 =
    "data/figure7/tracks/CTCF_IK1_rep1.FE.bw",
  CTCF_IK1_2 =
    "data/figure7/tracks/CTCF_IK1_rep2.FE.bw",

  ATAC_CON =
    "data/figure3/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw",
  ATAC_IK1 =
    "data/figure3/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw"
)

required <- c(
  hic_file,
  loop_file,
  reference_loop_file,
  unlist(bw)
)

missing <- required[!file.exists(required)]

if (length(missing)) {
  stop(
    "Missing inputs:\n",
    paste(missing, collapse = "\n")
  )
}

make_xscale <- function() {
  scale_x_continuous(
    limits = c(region_start, region_end),
    expand = c(0, 0),
    labels = function(x) {
      sprintf("%.1f", x / 1e6)
    }
  )
}

hic <- readRDS(hic_file)

mat_con <- hic$CTRL_pooled
mat_ik1 <- hic$IK1_pooled

con_dt <- as.data.table(
  mat_con@hic_2d
)[
  ,
  .(
    i,
    j,
    val_con = val
  )
]

ik1_dt <- as.data.table(
  mat_ik1@hic_2d
)[
  ,
  .(
    i,
    j,
    val_ik1 = val
  )
]

diff_dt <- merge(
  con_dt,
  ik1_dt,
  by = c("i", "j"),
  all = FALSE
)

diff_dt[
  ,
  val := val_ik1 - val_con
]

mat_diff <- mat_ik1

mat_diff@hic_2d <- diff_dt[
  ,
  .(
    i,
    j,
    val
  )
]

make_matrix <- function(
  mat,
  title,
  limits
) {

  p <- suppressMessages(
    dthic::add_matrix_plot(
      mat,
      qgr = region_gr,
      max_dist = 2500000,
      fill_limits = limits,
      show_insulation_range = FALSE,
      show_min = FALSE
    )
  )

  if (length(p$layers)) {
    p$layers[[1]]$aes_params$colour <- NA
  }

  p +
    labs(
      x = NULL,
      y = "Interaction distance (bp)",
      title = title
    ) +
    theme_minimal(base_size = 8) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(
        size = 9,
        face = "plain"
      ),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      legend.position = "none"
    )
}

p_con <- make_matrix(
  mat_con,
  "CON",
  c(-2, 2)
)

p_ik1 <- make_matrix(
  mat_ik1,
  "IK1",
  c(-2, 2)
)

p_diff <- suppressMessages(
  dthic::add_matrix_plot(
    mat_diff,
    qgr = region_gr,
    max_dist = 2500000,
    fill_limits = c(-2, 2),
    show_insulation_range = FALSE,
    show_min = FALSE
  )
)

if (length(p_diff$layers)) {
  p_diff$layers[[1]]$aes_params$colour <- NA
}

p_diff <- suppressMessages(
  p_diff +
    scale_fill_gradient2(
      low = "#2166ac",
      mid = "white",
      high = "#b2182b",
      midpoint = 0,
      limits = c(-2, 2),
      name = expression(Delta~"z-score")
    )
)

p_diff <- p_diff +
  labs(
    x = NULL,
    y = "Interaction distance (bp)",
    title = "IK1 - CON"
  ) +
  theme_minimal(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(
      size = 9,
      face = "plain"
    ),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    legend.position = "right"
  )

loops <- fread(loop_file)

loops[
  ,
  `:=`(
    x1 = (start1 + end1) / 2,
    x2 = (start2 + end2) / 2
  )
]

loops_local <- loops[
  chr1 == region_chr &
    chr2 == region_chr &
    x1 >= region_start &
    x1 <= region_end &
    x2 >= region_start &
    x2 <= region_end
]

arc_dt <- rbindlist(
  lapply(
    seq_len(nrow(loops_local)),
    function(i) {

      a <- min(
        loops_local$x1[i],
        loops_local$x2[i]
      )

      b <- max(
        loops_local$x1[i],
        loops_local$x2[i]
      )

      theta <- seq(
        0,
        pi,
        length.out = 100
      )

      data.table(
        loop_id =
          loops_local$loop_id[i],
        direction =
          loops_local$direction[i],
        x =
          (a + b) / 2 +
          (b - a) / 2 *
          cos(theta),
        y =
          (b - a) / 2 *
          sin(theta)
      )
    }
  )
)


reference_loops <- fread(
  reference_loop_file
)

reference_loops[
  ,
  loop_id := paste(
    chr1,
    start1,
    end1,
    chr2,
    start2,
    end2,
    sep = ":"
  )
]

reference_loops[
  ,
  `:=`(
    x1 = (start1 + end1) / 2,
    x2 = (start2 + end2) / 2
  )
]

reference_loops <- reference_loops[
  x1 >= region_start &
    x1 <= region_end &
    x2 >= region_start &
    x2 <= region_end
]

reference_arc_dt <- rbindlist(
  lapply(
    seq_len(nrow(reference_loops)),
    function(i) {

      a <- min(
        reference_loops$x1[i],
        reference_loops$x2[i]
      )

      b <- max(
        reference_loops$x1[i],
        reference_loops$x2[i]
      )

      theta <- seq(
        0,
        pi,
        length.out = 100
      )

      data.table(
        loop_id =
          reference_loops$loop_id[i],
        x =
          (a + b) / 2 +
          (b - a) / 2 *
          cos(theta),
        y =
          (b - a) / 2 *
          sin(theta)
      )
    }
  )
)

p_reference_loops <- ggplot(
  reference_arc_dt,
  aes(
    x = x,
    y = y,
    group = loop_id
  )
) +
  geom_line(
    colour = "black",
    linewidth = 0.28,
    alpha = 0.55
  ) +
  make_xscale() +
  labs(
    x = NULL,
    y = "CON HiChIP\nloops"
  ) +
  theme_classic(
    base_size = 8
  ) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title.y = element_text(
      size = 7
    )
  )

p_loops <- ggplot(
  arc_dt,
  aes(
    x = x,
    y = y,
    group = loop_id,
    colour = direction
  )
) +
  geom_line(
    linewidth = 0.55
  ) +
  scale_colour_manual(
    values = c(
      Loss = "#377EB8",
      Gain = "#E41A1C"
    ),
    name = NULL
  ) +
  make_xscale() +
  labs(
    x = NULL,
    y = "Differential\nHiChIP loops"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title.y = element_text(size = 7),
    legend.position = "top"
  )

starts <- seq(
  region_start,
  region_end,
  by = bin_width
)

bins <- GRanges(
  region_chr,
  IRanges(
    start = starts,
    end = pmin(
      starts + bin_width - 1L,
      region_end
    )
  )
)

bin_bw <- function(path) {

  gr <- import(
    path,
    which = region_gr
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
      score =
        sum(score * weight) /
        sum(weight)
    ),
    by = bin
  ]

  out[z$bin, score := z$score]

  out
}

average_bw <- function(
  path1,
  path2
) {

  x1 <- bin_bw(path1)
  x2 <- bin_bw(path2)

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

overlay_plot <- function(
  con_dt,
  ik1_dt,
  label,
  ymax,
  con_colour,
  ik1_colour
) {

  con_dt <- copy(con_dt)
  ik1_dt <- copy(ik1_dt)

  con_dt[
    ,
    score_plot := frollmean(
      score,
      3,
      align = "center",
      fill = NA_real_
    )
  ]

  ik1_dt[
    ,
    score_plot := frollmean(
      score,
      3,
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
      alpha = 0.28
    ) +
    geom_line(
      data = con_dt,
      aes(
        x = (start + end) / 2,
        y = pmin(score_plot, ymax)
      ),
      colour = con_colour,
      linewidth = 0.25
    ) +
    geom_area(
      data = ik1_dt,
      aes(
        x = (start + end) / 2,
        y = pmin(score_plot, ymax)
      ),
      fill = ik1_colour,
      alpha = 0.22
    ) +
    geom_line(
      data = ik1_dt,
      aes(
        x = (start + end) / 2,
        y = pmin(score_plot, ymax)
      ),
      colour = ik1_colour,
      linewidth = 0.38
    ) +
    make_xscale() +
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
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank(),
      axis.title.y = element_text(size = 7),
      axis.text.y = element_text(size = 6)
    )
}

h3_con <- bin_bw(
  bw$H3K27ac_CON
)

h3_ik1 <- bin_bw(
  bw$H3K27ac_IK1
)

ik_con <- average_bw(
  bw$IKAROS_CON_1,
  bw$IKAROS_CON_2
)

ik_ik1 <- average_bw(
  bw$IKAROS_IK1_1,
  bw$IKAROS_IK1_2
)

erg_con <- average_bw(
  bw$ERG_CON_1,
  bw$ERG_CON_2
)

erg_ik1 <- average_bw(
  bw$ERG_IK1_1,
  bw$ERG_IK1_2
)

ctcf_con <- average_bw(
  bw$CTCF_CON_1,
  bw$CTCF_CON_2
)

ctcf_ik1 <- average_bw(
  bw$CTCF_IK1_1,
  bw$CTCF_IK1_2
)

atac_con <- bin_bw(
  bw$ATAC_CON
)

atac_ik1 <- bin_bw(
  bw$ATAC_IK1
)

p_h3 <- overlay_plot(
  h3_con,
  h3_ik1,
  "H3K27ac",
  100,
  "#f4a582",
  "#b2182b"
)

p_ik <- overlay_plot(
  ik_con,
  ik_ik1,
  "IKAROS",
  15,
  "#92c5de",
  "#2166ac"
)

p_erg <- overlay_plot(
  erg_con,
  erg_ik1,
  "ERG",
  15,
  "#f4a582",
  "#e31a1c"
)

p_ctcf <- overlay_plot(
  ctcf_con,
  ctcf_ik1,
  "CTCF",
  15,
  "grey65",
  "grey20"
)

p_atac <- overlay_plot(
  atac_con,
  atac_ik1,
  "ATAC-seq",
  100,
  "#c7b9e8",
  "#5e3c99"
)

ex_all <- IKdata::rna.reference(
  feature.type = "exon"
)

genes_keep <- c(
  "MYC",
  "PVT1",
  "CCDC26"
)

ex_local <- ex_all[
  as.character(seqnames(ex_all)) ==
    region_chr &
    end(ex_all) >= region_start &
    start(ex_all) <= region_end &
    ex_all$gene_name %in% genes_keep
]

gene_dt <- as.data.table(
  as.data.frame(ex_local)
)

gene_span <- gene_dt[
  ,
  .(
    gene_start = min(start),
    gene_end = max(end),
    strand = as.character(strand[1])
  ),
  by = gene_name
]

gene_span[
  ,
  y := match(
    gene_name,
    genes_keep
  )
]

gene_span[
  ,
  `:=`(
    arrow_start =
      fifelse(
        strand == "+",
        gene_start,
        gene_end
      ),
    arrow_end =
      fifelse(
        strand == "+",
        gene_end,
        gene_start
      )
  )
]

gene_dt <- merge(
  gene_dt,
  gene_span[
    ,
    .(
      gene_name,
      y
    )
  ],
  by = "gene_name"
)

p_gene <- ggplot() +
  geom_segment(
    data = gene_span,
    aes(
      x = arrow_start,
      xend = arrow_end,
      y = y,
      yend = y
    ),
    arrow = grid::arrow(
      length = grid::unit(
        0.05,
        "in"
      ),
      type = "closed"
    ),
    linewidth = 0.4
  ) +
  geom_rect(
    data = gene_dt,
    aes(
      xmin = start,
      xmax = end,
      ymin = y - 0.12,
      ymax = y + 0.12
    ),
    fill = "black"
  ) +
  geom_text(
    data = gene_span,
    aes(
      x = (
        gene_start +
        gene_end
      ) / 2,
      y = y + 0.35,
      label = gene_name
    ),
    fontface = "italic",
    size = 3
  ) +
  make_xscale() +
  scale_y_continuous(
    limits = c(
      0.5,
      length(genes_keep) + 0.8
    )
  ) +
  labs(
    x = "chr8 position (Mb)",
    y = "Genes"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank()
  )

fig <- (
  p_con /
    p_ik1 /
    p_diff /
    p_reference_loops /
    p_loops /
    p_h3 /
    p_ik /
    p_erg /
    p_ctcf /
    p_atac /
    p_gene
) +
  plot_layout(
    heights = c(
      2.2,
      2.2,
      2.2,
      1.0,
      1.0,
      0.7,
      0.7,
      0.7,
      0.7,
      0.7,
      1.1
    )
  )

out_dir <-
  "output/supplemental_figure8/final"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  file.path(
    out_dir,
    "SFigure8A_MYC_CCDC26_locus.pdf"
  ),
  fig,
  width = 7.2,
  height = 11.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    out_dir,
    "SFigure8A_MYC_CCDC26_locus.png"
  ),
  fig,
  width = 7.2,
  height = 11.5,
  dpi = 300,
  bg = "white"
)

fwrite(
  loops_local,
  "output/supplemental_figure8/source_data/SFigure8A_MYC_CCDC26_differential_loops.tsv",
  sep = "\t"
)
