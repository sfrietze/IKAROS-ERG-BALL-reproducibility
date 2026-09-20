suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(dthic)
  library(ggplot2)
  library(patchwork)
  library(IKdata)
})

target_gene <- "ITGA6"
wide_flank_bp <- 300000L

# ITGA6 zoom is defined from significant loss loops that contact
# the ITGA6 promoter/TSS. These can be adjusted after QC.
promoter_flank_bp <- 10000L
zoom_padding_bp <- 35000L

bin_width <- 250L

loop_file <- "output/figure7/source_data/Figure7G_significant_loops_FDR005.tsv"
h3_down_file <- "data/figure6/regions/H3K27ac_down_centered.bed"
h3_up_file <- "data/figure6/regions/H3K27ac_up_centered.bed"

hic_file <- "data/derived/figure6/hic_mats_pooled.10kb.Rds"

bw <- list(
  H3K27ac_CON = "data/figure7/tracks/H3K27ac_CON.rpkm.bw",
  H3K27ac_IK1 = "data/figure7/tracks/H3K27ac_IK1.rpkm.bw",
  IKAROS_CON_1 = "data/supplemental_figure4/bigwig/IKAROS_CON_rep1.FE.bw",
  IKAROS_CON_2 = "data/supplemental_figure4/bigwig/IKAROS_CON_rep2.FE.bw",
  IKAROS_IK1_1 = "data/supplemental_figure4/bigwig/IKAROS_IK1_rep1.FE.bw",
  IKAROS_IK1_2 = "data/supplemental_figure4/bigwig/IKAROS_IK1_rep2.FE.bw",
  ERG_CON_1 = "data/supplemental_figure4/bigwig/ERG_CON_rep1.FE.bw",
  ERG_CON_2 = "data/supplemental_figure4/bigwig/ERG_CON_rep2.FE.bw",
  ERG_IK1_1 = "data/supplemental_figure4/bigwig/ERG_IK1_rep1.FE.bw",
  ERG_IK1_2 = "data/supplemental_figure4/bigwig/ERG_IK1_rep2.FE.bw",
  CTCF_CON_1 = "data/figure7/tracks/CTCF_CON_rep1.FE.bw",
  CTCF_CON_2 = "data/figure7/tracks/CTCF_CON_rep2.FE.bw",
  CTCF_IK1_1 = "data/figure7/tracks/CTCF_IK1_rep1.FE.bw",
  CTCF_IK1_2 = "data/figure7/tracks/CTCF_IK1_rep2.FE.bw",

  ATAC_CON = "data/figure3/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw",
  ATAC_IK1 = "data/figure3/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw"
)

required <- c(loop_file, h3_down_file, h3_up_file, hic_file, unlist(bw))
missing <- required[!file.exists(required)]

if (length(missing)) {
  stop("Missing inputs:\n", paste(missing, collapse = "\n"))
}

ex_all <- IKdata::rna.reference(feature.type = "exon")

target_gr <- ex_all[
  !is.na(ex_all$gene_name) &
    ex_all$gene_name == target_gene
]

if (!length(target_gr)) {
  stop("Gene not found in IKdata reference: ", target_gene)
}

target_range <- range(target_gr, ignore.strand = TRUE)
region_chr <- as.character(seqnames(target_range))[1]
wide_start <- max(1L, start(target_range) - wide_flank_bp)
wide_end <- end(target_range) + wide_flank_bp

wide_gr <- GRanges(
  region_chr,
  IRanges(
    wide_start,
    wide_end
  )
)

wide_genes <- unique(
  mcols(
    subsetByOverlaps(ex_all, wide_gr)
  )$gene_name
)

wide_genes <- sort(
  wide_genes[
    !is.na(wide_genes)
  ]
)

cat(
  "Genes in wide ITGA6 interval:\n",
  paste(
    wide_genes,
    collapse = ", "
  ),
  "\n"
)

make_xscale <- function(start_bp, end_bp) {
  scale_x_continuous(
    limits = c(start_bp, end_bp),
    expand = c(0, 0),
    labels = function(x) sprintf("%.2f", x / 1e6)
  )
}

hic <- readRDS(hic_file)
mat_ctrl <- hic$CTRL_pooled
mat_ik1 <- hic$IK1_pooled

ctrl <- as.data.table(mat_ctrl@hic_2d)[, .(i, j, val_ctrl = val)]
ik1 <- as.data.table(mat_ik1@hic_2d)[, .(i, j, val_ik1 = val)]

matched <- merge(ctrl, ik1, by = c("i", "j"), all = FALSE)
matched[, val := val_ik1 - val_ctrl]

mat_diff <- mat_ik1
mat_diff@hic_2d <- matched[, .(i, j, val)]


loops <- fread(loop_file)

loops[, `:=`(
  x1 = (start1 + end1) / 2,
  x2 = (start2 + end2) / 2
)]

# ------------------------------------------------------------
# ITGA6 promoter / TSS
# ------------------------------------------------------------

target_strand <- as.character(
  unique(
    strand(target_gr)
  )
)[1]

target_tss <- if (
  target_strand == "-"
) {
  end(target_range)
} else {
  start(target_range)
}

promoter_start <- max(
  1L,
  target_tss -
    promoter_flank_bp
)

promoter_end <-
  target_tss +
  promoter_flank_bp

cat(
  "\n===== ITGA6 LOCUS =====\n",
  "Chromosome: ", region_chr, "\n",
  "Gene: ", start(target_range), "-", end(target_range), "\n",
  "Strand: ", target_strand, "\n",
  "TSS: ", target_tss, "\n",
  "Promoter window: ",
  promoter_start, "-", promoter_end, "\n",
  sep = ""
)

# ------------------------------------------------------------
# Find significant LOSS loops whose first or second anchor
# overlaps the ITGA6 promoter window.
# ------------------------------------------------------------

itga6_loss_loops <- loops[
  direction == "Loss" &
    chr1 == region_chr &
    chr2 == region_chr &
    (
      (
        end1 >= promoter_start &
        start1 <= promoter_end
      ) |
      (
        end2 >= promoter_start &
        start2 <= promoter_end
      )
    )
]

cat(
  "Loss loops contacting ITGA6 promoter: ",
  nrow(itga6_loss_loops),
  "\n",
  sep = ""
)

# ------------------------------------------------------------
# Final publication zoom after visual QC.
# Extend upstream to capture the full loss-loop/enhancer cluster
# while retaining the current downstream boundary.
# ------------------------------------------------------------

zoom_start <- 172230000L
zoom_end   <- 172525000L

cat(
  "
Using fixed ITGA6 publication zoom: ",
  region_chr, ":",
  zoom_start, "-",
  zoom_end,
  " (",
  sprintf("%.3f", zoom_start / 1e6),
  "-",
  sprintf("%.3f", zoom_end / 1e6),
  " Mb)
",
  sep = ""
)

zoom_gr <- GRanges(
  region_chr,
  IRanges(
    zoom_start,
    zoom_end
  )
)

zoom_genes <- unique(
  mcols(
    subsetByOverlaps(
      ex_all,
      zoom_gr
    )
  )$gene_name
)

zoom_genes <- sort(
  zoom_genes[
    !is.na(zoom_genes)
  ]
)

cat(
  "\nAuto ITGA6 zoom: ",
  region_chr, ":",
  zoom_start, "-",
  zoom_end, "\n",
  "Width: ",
  zoom_end - zoom_start + 1,
  " bp\n",
  "Genes in zoom: ",
  paste(
    zoom_genes,
    collapse = ", "
  ),
  "\n\n",
  sep = ""
)

make_arc_data <- function(dt, start_bp, end_bp) {
  x <- dt[
    chr1 == region_chr &
      chr2 == region_chr &
      (
        (x1 >= start_bp & x1 <= end_bp) |
          (x2 >= start_bp & x2 <= end_bp)
      )
  ]

  if (!nrow(x)) {
    return(data.table())
  }

  rbindlist(
    lapply(
      seq_len(nrow(x)),
      function(i) {
        a <- min(x$x1[i], x$x2[i])
        b <- max(x$x1[i], x$x2[i])
        theta <- seq(0, pi, length.out = 100)

        data.table(
          loop_id = x$loop_id[i],
          direction = x$direction[i],
          x = (a + b) / 2 + (b - a) / 2 * cos(theta),
          y = (b - a) / 2 * sin(theta)
        )
      }
    )
  )
}

make_loop_plot <- function(arc_dt, start_bp, end_bp, label) {
  if (!nrow(arc_dt)) {
    return(
      ggplot() +
        make_xscale(start_bp, end_bp) +
        theme_void()
    )
  }

  ggplot(
    arc_dt,
    aes(
      x = x,
      y = y,
      group = loop_id,
      colour = direction
    )
  ) +
    geom_line(linewidth = 0.55) +
    scale_colour_manual(
      values = c(
        Loss = "#2166ac",
        Gain = "#b2182b"
      ),
      guide = "none"
    ) +
    make_xscale(
      start_bp,
      end_bp
    ) +
    labs(
      x = NULL,
      y = label
    ) +
    theme_classic(base_size = 8) +
    theme(
      axis.title.y = element_text(size = 7),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank()
    )
}


make_itga6_tss_plot <- function(
  start_bp,
  end_bp
) {

  gene_start <- max(
    start(target_range),
    start_bp
  )

  gene_end <- min(
    end(target_range),
    end_bp
  )

  if (
    gene_start > gene_end
  ) {
    return(
      ggplot() +
        make_xscale(
          start_bp,
          end_bp
        ) +
        theme_void()
    )
  }

  x_arrow_start <- if (
    target_strand == "-"
  ) {
    gene_end
  } else {
    gene_start
  }

  x_arrow_end <- if (
    target_strand == "-"
  ) {
    gene_start
  } else {
    gene_end
  }

  ggplot() +

    geom_segment(
      aes(
        x = x_arrow_start,
        xend = x_arrow_end,
        y = 0.50,
        yend = 0.50
      ),
      linewidth = 0.65,
      colour = "black",
      arrow = grid::arrow(
        length = grid::unit(
          0.045,
          "in"
        ),
        type = "closed"
      )
    ) +

    geom_vline(
      xintercept = target_tss,
      linewidth = 0.55,
      colour = "black",
      linetype = "dashed"
    ) +

    annotate(
      "text",
      x = (
        gene_start +
          gene_end
      ) / 2,
      y = 0.80,
      label = "ITGA6",
      fontface = "bold.italic",
      size = 3.0
    ) +

    annotate(
      "text",
      x = target_tss,
      y = 0.18,
      label = "TSS",
      size = 2.2,
      hjust = ifelse(
        target_strand == "-",
        0,
        1
      )
    ) +

    make_xscale(
      start_bp,
      end_bp
    ) +

    scale_y_continuous(
      limits = c(
        0,
        1
      )
    ) +

    labs(
      x = NULL,
      y = "ITGA6"
    ) +

    theme_classic(
      base_size = 8
    ) +

    theme(
      axis.title.y = element_text(
        size = 7,
        face = "bold"
      ),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      plot.margin = margin(
        0,
        4,
        0,
        4
      )
    )
}


make_locus_plot <- function(
  region_gr,
  start_bp,
  end_bp,
  region_name,
  out_stub
) {

  p_heat <- suppressMessages(
    dthic::add_matrix_plot(
      mat_diff,
      qgr = region_gr,
      max_dist = width(region_gr),
      fill_limits = c(-2, 2),
      show_insulation_range = FALSE,
      show_min = FALSE
    )
  )

  if (length(p_heat$layers)) {
    p_heat$layers[[1]]$aes_params$colour <- NA
  }

  p_heat <- suppressMessages(
    p_heat +
      scale_fill_gradient2(
        low = "#2166ac",
        mid = "white",
        high = "#b2182b",
        midpoint = 0,
        limits = c(-2, 2),
        name = expression(Delta~"z-score")
      )
  )

  p_heat <- p_heat +
    labs(
      x = NULL,
      y = "IK1 - CON",
      title = region_name
    ) +
    theme_minimal(base_size = 8.5) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(size = 10, face = "bold"),
      axis.text = element_text(size = 7),
      axis.title.y = element_text(size = 7),
      legend.position = "right"
    )

  arc_dt <- make_arc_data(
    loops,
    start_bp,
    end_bp
  )

  p_loops <- make_loop_plot(
    arc_dt,
    start_bp,
    end_bp,
    "Differential\nloops"
  )

  # Dedicated ITGA6 gene/TSS row directly below the loop arcs.
  p_itga6 <- make_itga6_tss_plot(
    start_bp,
    end_bp
  )

  read_h3_region <- function(path, feature) {
    x <- fread(path, header = FALSE)
    setnames(x, 1:3, c("seqnames", "start", "end"))

    x[
      seqnames %chin% region_chr &
        end >= start_bp &
        start <= end_bp,
      .(
        start = pmax(start, start_bp),
        end = pmin(end, end_bp),
        feature = feature
      )
    ]
  }

  h3_diff <- rbind(
    read_h3_region(h3_down_file, "down"),
    read_h3_region(h3_up_file, "up")
  )

  if (nrow(h3_diff)) {
    h3_diff[, `:=`(
      center = (start + end) / 2,
      y = fifelse(feature == "down", 1, 2)
    )]

    min_width <- max(
      1000L,
      as.integer((end_bp - start_bp) / 150)
    )

    h3_diff[, display_start := pmax(
      center - min_width / 2,
      start_bp
    )]

    h3_diff[, display_end := pmin(
      center + min_width / 2,
      end_bp
    )]

    p_h3_diff <- ggplot(h3_diff) +
      geom_rect(
        aes(
          xmin = display_start,
          xmax = display_end,
          ymin = y - 0.3,
          ymax = y + 0.3,
          fill = feature
        ),
        colour = NA
      ) +
      scale_fill_manual(
        values = c(
          down = "#2166ac",
          up = "#b2182b"
        ),
        guide = "none"
      ) +
      make_xscale(start_bp, end_bp) +
      scale_y_continuous(
        breaks = c(1, 2),
        labels = c(
          "H3K27ac down",
          "H3K27ac up"
        ),
        limits = c(0.5, 2.5)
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
        axis.line = element_blank()
      )
  } else {
    p_h3_diff <- ggplot() +
      make_xscale(start_bp, end_bp) +
      theme_void()
  }

  starts <- seq(
    start_bp,
    end_bp,
    by = bin_width
  )

  bins <- GRanges(
    region_chr,
    IRanges(
      start = starts,
      end = pmin(
        starts + bin_width - 1L,
        end_bp
      )
    )
  )

  bin_bw_region <- function(path) {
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
    z <- subjectHits(hits)

    ov_start <- pmax(
      start(bins)[q],
      start(gr)[z]
    )

    ov_end <- pmin(
      end(bins)[q],
      end(gr)[z]
    )

    weight <- pmax(
      0,
      ov_end - ov_start + 1
    )

    tmp <- data.table(
      bin = q,
      score = as.numeric(
        mcols(gr)$score[z]
      ),
      weight = weight
    )

    tmp <- tmp[
      is.finite(score) &
        weight > 0,
      .(
        score = sum(
          score * weight
        ) / sum(weight)
      ),
      by = bin
    ]

    out[tmp$bin, score := tmp$score]
    out
  }

  average_bw_region <- function(path1, path2) {
    x1 <- bin_bw_region(path1)
    x2 <- bin_bw_region(path2)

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

  overlay_signal_plot_region <- function(
    con_dt,
    ik1_dt,
    label,
    ymax,
    con_colour,
    ik1_colour
  ) {
    con_dt <- copy(con_dt)[is.finite(score)]
    ik1_dt <- copy(ik1_dt)[is.finite(score)]

    con_dt[, score_plot := frollmean(
      score,
      n = 3,
      align = "center",
      fill = NA_real_
    )]

    ik1_dt[, score_plot := frollmean(
      score,
      n = 3,
      align = "center",
      fill = NA_real_
    )]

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
        linewidth = 0.25
      ) +
      geom_area(
        data = ik1_dt,
        aes(
          x = (start + end) / 2,
          y = pmin(score_plot, ymax)
        ),
        fill = ik1_colour,
        alpha = 0.22,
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
      make_xscale(
        start_bp,
        end_bp
      ) +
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
        plot.margin = margin(
          0.5,
          4,
          0.5,
          4
        )
      )
  }

  safe_ymax <- function(...) {
    y <- max(
      c(...),
      na.rm = TRUE
    )

    if (!is.finite(y) || y <= 0) {
      1
    } else {
      y
    }
  }

  h3_con <- bin_bw_region(
    bw$H3K27ac_CON
  )

  h3_ik1 <- bin_bw_region(
    bw$H3K27ac_IK1
  )

  ikaros_con <- average_bw_region(
    bw$IKAROS_CON_1,
    bw$IKAROS_CON_2
  )

  ikaros_ik1 <- average_bw_region(
    bw$IKAROS_IK1_1,
    bw$IKAROS_IK1_2
  )

  erg_con <- average_bw_region(
    bw$ERG_CON_1,
    bw$ERG_CON_2
  )

  erg_ik1 <- average_bw_region(
    bw$ERG_IK1_1,
    bw$ERG_IK1_2
  )

  # Replicate-averaged CTCF profiles
  ctcf_con <- average_bw_region(
    bw$CTCF_CON_1,
    bw$CTCF_CON_2
  )

  ctcf_ik1 <- average_bw_region(
    bw$CTCF_IK1_1,
    bw$CTCF_IK1_2
  )

  atac_con <- bin_bw_region(
    bw$ATAC_CON
  )

  atac_ik1 <- bin_bw_region(
    bw$ATAC_IK1
  )

  p_h3 <- overlay_signal_plot_region(
    h3_con,
    h3_ik1,
    "H3K27ac",
    safe_ymax(
      h3_con$score,
      h3_ik1$score
    ),
    "#efb4a2",
    "#b2182b"
  )

  p_ikaros <- overlay_signal_plot_region(
    ikaros_con,
    ikaros_ik1,
    "IKAROS",
    safe_ymax(
      ikaros_con$score,
      ikaros_ik1$score
    ),
    "#9ecae1",
    "#2166ac"
  )

  p_erg <- overlay_signal_plot_region(
    erg_con,
    erg_ik1,
    "ERG",
    safe_ymax(
      erg_con$score,
      erg_ik1$score
    ),
    "#fcae91",
    "#cb181d"
  )

  # Plot IK1 first and CON second so the CON accessibility
  # profile is not obscured by the darker IK1 signal.
  # CTCF architectural track.
  #
  # IK1 is passed first and CON second so the CON profile
  # is drawn last/on top and remains visible.
  p_ctcf <- overlay_signal_plot_region(
    ctcf_ik1,
    ctcf_con,
    "CTCF",
    safe_ymax(
      ctcf_con$score,
      ctcf_ik1$score
    ),
    "grey70",
    "grey20"
  )

  # ATAC: draw IK1 underneath and CON on top so the
  # baseline accessibility profile remains visible.
  p_atac <- overlay_signal_plot_region(
    atac_ik1,
    atac_con,
    "ATAC-seq",
    150,
    "#54278f",
    "#bcbddc"
  )

  ex_local <- ex_all[
    as.character(seqnames(ex_all)) == region_chr &
      end(ex_all) >= start_bp &
      start(ex_all) <= end_bp &
      !is.na(ex_all$gene_name)
  ]

  gene_dt <- as.data.table(
    as.data.frame(ex_local)
  )

  gene_span <- gene_dt[
    ,
    .(
      gene_start = max(
        min(start),
        start_bp
      ),
      gene_end = min(
        max(end),
        end_bp
      ),
      strand = as.character(
        strand[1]
      )
    ),
    by = gene_name
  ][order(gene_start)]

  gene_span[
    ,
    highlight := gene_name == target_gene
  ]

  gene_span[
    ,
    y := seq_len(.N)
  ]

  gene_span[, `:=`(
    arrow_start = fifelse(
      strand == "+",
      gene_start,
      gene_end
    ),
    arrow_end = fifelse(
      strand == "+",
      gene_end,
      gene_start
    )
  )]

  gene_dt <- merge(
    gene_dt,
    gene_span[
      ,
      .(
        gene_name,
        y,
        highlight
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
        yend = y,
        linewidth = highlight
      ),
      arrow = grid::arrow(
        length = grid::unit(
          0.05,
          "in"
        ),
        type = "closed"
      )
    ) +
    scale_linewidth_manual(
      values = c(
        `FALSE` = 0.25,
        `TRUE` = 0.8
      ),
      guide = "none"
    ) +
    geom_rect(
      data = gene_dt,
      aes(
        xmin = pmax(start, start_bp),
        xmax = pmin(end, end_bp),
        ymin = y - 0.15,
        ymax = y + 0.15,
        fill = highlight
      ),
      colour = NA
    ) +
    scale_fill_manual(
      values = c(
        `FALSE` = "grey60",
        `TRUE` = "black"
      ),
      guide = "none"
    ) +
    geom_text(
      data = gene_span[
        highlight == FALSE
      ],
      aes(
        x = (
          gene_start +
            gene_end
        ) / 2,
        y = y + 0.35,
        label = gene_name
      ),
      fontface = "italic",
      size = 2.4,
      check_overlap = TRUE
    ) +
    geom_text(
      data = gene_span[
        highlight == TRUE
      ],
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
    make_xscale(
      start_bp,
      end_bp
    ) +
    scale_y_continuous(
      limits = c(
        0.5,
        max(gene_span$y) + 0.8
      )
    ) +
    labs(
      x = paste0(
        region_chr,
        " position (Mb)"
      ),
      y = "Genes"
    ) +
    theme_classic(base_size = 8) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank()
    )

  p <- (
    p_heat /
      p_loops /
      p_itga6 /
      p_h3_diff /
      p_h3 /
      p_ikaros /
      p_erg /
      p_ctcf /
      p_atac /
      p_gene
  ) +
    plot_layout(
      heights = c(
        3.3,   # differential contact map
        1.15,  # differential loops
        0.50,  # ITGA6 gene/TSS
        0.52,  # differential H3K27ac regions
        0.88,  # H3K27ac signal
        0.88,  # IKAROS signal
        0.88,  # ERG signal
        0.78,  # CTCF signal
        0.88,  # ATAC signal
        1.15   # local gene models
      )
    )

  ggsave(
    paste0(
      out_stub,
      ".pdf"
    ),
    p,
    width = 8.5,
    height = 10.2,
    device = cairo_pdf
  )

  ggsave(
    paste0(
      out_stub,
      ".png"
    ),
    p,
    width = 8.5,
    height = 10.2,
    dpi = 300,
    bg = "white"
  )

  genes_here <- sort(
    unique(
      gene_span$gene_name
    )
  )

  cat(
    "\n",
    region_name,
    "\n",
    region_chr,
    ":",
    start_bp,
    "-",
    end_bp,
    "\n",
    sep = ""
  )

  cat(
    "Genes: ",
    paste(
      genes_here,
      collapse = ", "
    ),
    "\n",
    sep = ""
  )

  cat(
    "Differential loops: ",
    uniqueN(
      arc_dt$loop_id
    ),
    "\n",
    sep = ""
  )
}

out_dir <- "output/figure7/final"
dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

make_locus_plot(
  wide_gr,
  wide_start,
  wide_end,
  "ITGA6 locus — wide",
  file.path(
    out_dir,
    "Figure7G_ITGA6_wide"
  )
)

make_locus_plot(
  zoom_gr,
  zoom_start,
  zoom_end,
  "ITGA6 locus — promoter-linked enhancer cluster",
  file.path(
    out_dir,
    "Figure7G_ITGA6_zoom"
  )
)
