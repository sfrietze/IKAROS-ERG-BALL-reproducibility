suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(ggplot2)
  library(patchwork)
  library(IKdata)
})

seqnames <- "chr8"
region_start <- 129350000L
region_end <- 129750000L
domain_start <- 129410000L
domain_end <- 129690000L

loop_file <- paste0(
  "output/figure7/source_data/",
  "Figure7H_CCDC26_differential_domain_loops.tsv"
)

bw <- list(
  ATAC_CON = "data/atac/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw",
  ATAC_IK1 = "data/atac/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw",
  IKAROS_CON_1 = "data/supplemental_figure4/bigwig/IKAROS_CON_rep1.FE.bw",
  IKAROS_CON_2 = "data/supplemental_figure4/bigwig/IKAROS_CON_rep2.FE.bw",
  IKAROS_IK1_1 = "data/supplemental_figure4/bigwig/IKAROS_IK1_rep1.FE.bw",
  IKAROS_IK1_2 = "data/supplemental_figure4/bigwig/IKAROS_IK1_rep2.FE.bw",
  ERG_CON_1 = "data/supplemental_figure4/bigwig/ERG_CON_rep1.FE.bw",
  ERG_CON_2 = "data/supplemental_figure4/bigwig/ERG_CON_rep2.FE.bw",
  ERG_IK1_1 = "data/supplemental_figure4/bigwig/ERG_IK1_rep1.FE.bw",
  ERG_IK1_2 = "data/supplemental_figure4/bigwig/ERG_IK1_rep2.FE.bw"
)

missing_bw <- names(bw)[!file.exists(unlist(bw))]
if (length(missing_bw)) {
  stop("Missing bigWig files: ", paste(missing_bw, collapse = ", "))
}

h3_down_file <- "data/figure5/regions/H3K27ac_down_centered.bed"
h3_up_file <- "data/figure5/regions/H3K27ac_up_centered.bed"

stopifnot(
  file.exists(loop_file),
  file.exists(h3_down_file),
  file.exists(h3_up_file)
)

qgr <- GRanges(
  seqnames,
  IRanges(region_start, region_end)
)

xscale <- scale_x_continuous(
  limits = c(region_start, region_end),
  expand = c(0, 0),
  breaks = seq(region_start, region_end, by = 100000),
  labels = function(x) sprintf("%.2f", x / 1e6)
)

import_bw <- function(path) {
  gr <- import(
    path,
    which = qgr
  )

  if (!length(gr)) {
    return(
      data.table(
        start = integer(),
        end = integer(),
        score = numeric()
      )
    )
  }

  data.table(
    start = start(gr),
    end = end(gr),
    score = mcols(gr)$score
  )
}

bin_bw <- function(path, bin_width = 250L) {
  gr <- import(path, which = qgr)

  starts <- seq(
    region_start,
    region_end,
    by = bin_width
  )

  bins <- GRanges(
    region_chr,
    IRanges(
      start = starts,
      end = pmin(starts + bin_width - 1L, region_end)
    )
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

  tmp <- data.table(
    bin = queryHits(hits),
    score = as.numeric(mcols(gr)$score[subjectHits(hits)])
  )

  tmp <- tmp[
    is.finite(score),
    .(score = max(score)),
    by = bin
  ]

  out[
    tmp$bin,
    score := tmp$score
  ]

  out
}

average_bw <- function(path1, path2) {
  a <- import_bw(path1)
  b <- import_bw(path2)

  if (!nrow(a) || !nrow(b)) {
    stop("Empty bigWig import.")
  }

  x <- merge(
    a,
    b,
    by = c("start", "end"),
    all = TRUE,
    suffixes = c("_1", "_2")
  )

  x[is.na(score_1), score_1 := 0]
  x[is.na(score_2), score_2 := 0]

  x[
    ,
    score := rowMeans(
      cbind(score_1, score_2)
    )
  ]

  x[
    ,
    .(
      start,
      end,
      score
    )
  ]
}

make_signal_plot <- function(
  dt,
  label,
  ymax = NULL,
  show_x = FALSE
) {
  if (is.null(ymax)) {
    ymax <- max(dt$score, na.rm = TRUE)
  }

  p <- ggplot(dt) +
    geom_rect(
      aes(
        xmin = start,
        xmax = end,
        ymin = 0,
        ymax = score
      ),
      linewidth = 0
    ) +
    xscale +
    coord_cartesian(
      ylim = c(0, ymax)
    ) +
    labs(
      x = if (show_x) "chr8 position (Mb)" else NULL,
      y = label
    ) +
    theme_classic(
      base_size = 9
    ) +
    theme(
      axis.title.y = element_text(
        size = 8,
        angle = 90,
        margin = margin(r = 4)
      ),
      axis.text.y = element_text(size = 7),
      axis.ticks.y = element_line(linewidth = 0.3),
      axis.line.y = element_line(linewidth = 0.3),
      axis.line.x = if (show_x) {
        element_line(linewidth = 0.3)
      } else {
        element_blank()
      },
      axis.text.x = if (show_x) {
        element_text(size = 8)
      } else {
        element_blank()
      },
      axis.ticks.x = if (show_x) {
        element_line(linewidth = 0.3)
      } else {
        element_blank()
      },
      plot.margin = margin(1, 5, 1, 5)
    )

  p
}

loops <- fread(loop_file)

loops[
  ,
  `:=`(
    x1 = (start1 + end1) / 2,
    x2 = (start2 + end2) / 2
  )
]

arc_points <- rbindlist(
  lapply(
    seq_len(nrow(loops)),
    function(i) {
      a <- min(loops$x1[i], loops$x2[i])
      b <- max(loops$x1[i], loops$x2[i])
      theta <- seq(0, pi, length.out = 100)

      data.table(
        loop_id = loops$loop_id[i],
        x = (a + b) / 2 + (b - a) / 2 * cos(theta),
        y = (b - a) / 2 * sin(theta)
      )
    }
  )
)

p_loops <- ggplot(
  arc_points,
  aes(
    x = x,
    y = y,
    group = loop_id
  )
) +
  geom_line(
    linewidth = 0.55,
    colour = "#377EB8"
  ) +
  annotate(
    "segment",
    x = domain_start,
    xend = domain_end,
    y = 0,
    yend = 0,
    linewidth = 2.2,
    colour = "black"
  ) +
  xscale +
  labs(
    x = NULL,
    y = "Differential\nloops"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.title.y = element_text(
      size = 8,
      angle = 90,
      margin = margin(r = 4)
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    plot.margin = margin(1, 5, 1, 5)
  )

h3_down <- fread(
  h3_down_file,
  header = FALSE
)

h3_up <- fread(
  h3_up_file,
  header = FALSE
)

setnames(
  h3_down,
  1:3,
  c("seqnames", "start", "end")
)

setnames(
  h3_up,
  1:3,
  c("seqnames", "start", "end")
)

h3 <- rbind(
  h3_down[
    seqnames %chin% "chr8" &
      end >= region_start &
      start <= region_end,
    .(
      start,
      end,
      feature = "H3K27ac down"
    )
  ],
  h3_up[
    seqnames %chin% "chr8" &
      end >= region_start &
      start <= region_end,
    .(
      start,
      end,
      feature = "H3K27ac up"
    )
  ]
)

h3[
  ,
  feature := factor(
    feature,
    levels = c(
      "H3K27ac up",
      "H3K27ac down"
    )
  )
]

p_h3 <- ggplot(
  h3
) +
  geom_rect(
    aes(
      xmin = start,
      xmax = end,
      ymin = as.numeric(feature) - 0.28,
      ymax = as.numeric(feature) + 0.28
    )
  ) +
  xscale +
  scale_y_continuous(
    breaks = 1:2,
    labels = levels(h3$feature)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.y = element_text(size = 8),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    plot.margin = margin(1, 5, 1, 5)
  )

atac_con <- bin_bw(
  bw$ATAC_CON,
  bin_width = 250L
)

atac_ik1 <- bin_bw(
  bw$ATAC_IK1,
  bin_width = 250L
)

ikaros_con <- average_bw(
  bw$IKAROS_CON_1,
  bw$IKAROS_CON_2
)

ikaros_ik1 <- average_bw(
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

atac_ymax <- max(
  c(
    atac_con$score,
    atac_ik1$score
  ),
  na.rm = TRUE
)

ikaros_ymax <- max(
  c(
    ikaros_con$score,
    ikaros_ik1$score
  ),
  na.rm = TRUE
)

erg_ymax <- max(
  c(
    erg_con$score,
    erg_ik1$score
  ),
  na.rm = TRUE
)

p_atac_con <- make_signal_plot(
  atac_con,
  "ATAC\nCON",
  atac_ymax
)

p_atac_ik1 <- make_signal_plot(
  atac_ik1,
  "ATAC\nIK1",
  atac_ymax
)

p_ikaros_con <- make_signal_plot(
  ikaros_con,
  "IKAROS\nCON",
  ikaros_ymax
)

p_ikaros_ik1 <- make_signal_plot(
  ikaros_ik1,
  "IKAROS\nIK1",
  ikaros_ymax
)

p_erg_con <- make_signal_plot(
  erg_con,
  "ERG\nCON",
  erg_ymax
)

p_erg_ik1 <- make_signal_plot(
  erg_ik1,
  "ERG\nIK1",
  erg_ymax
)

ex <- IKdata::rna.reference(
  feature.type = "exon"
)

ex <- ex[
  as.character(seqnames(ex)) == seqnames &
    end(ex) >= region_start &
    start(ex) <= region_end
]

gene_dt <- as.data.table(
  as.data.frame(ex)
)

gene_dt <- gene_dt[
  !is.na(gene_name)
]

gene_span <- gene_dt[
  ,
  .(
    start = min(start),
    end = max(end),
    strand = as.character(strand[1])
  ),
  by = gene_name
]

gene_span[
  ,
  y := seq_len(.N)
]

p_gene <- ggplot(
  gene_span
) +
  geom_segment(
    aes(
      x = start,
      xend = end,
      y = y,
      yend = y
    ),
    linewidth = 0.7
  ) +
  geom_text(
    aes(
      x = (start + end) / 2,
      y = y + 0.22,
      label = gene_name
    ),
    fontface = "italic",
    size = 3
  ) +
  xscale +
  scale_y_continuous(
    limits = c(
      0.5,
      max(gene_span$y) + 0.6
    )
  ) +
  labs(
    x = "chr8 position (Mb)",
    y = "Genes"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.title.y = element_text(
      size = 8,
      angle = 90,
      margin = margin(r = 4)
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.text.x = element_text(size = 8),
    plot.margin = margin(1, 5, 1, 5)
  )

p <- (
  p_loops /
  p_h3 /
  p_ikaros_con /
  p_ikaros_ik1 /
  p_erg_con /
  p_erg_ik1 /
  p_atac_con /
  p_atac_ik1 /
  p_gene
) +
  plot_layout(
    heights = c(
      3.0,
      0.8,
      0.75,
      0.75,
      0.75,
      0.75,
      0.75,
      0.75,
      1.2
    )
  ) +
  plot_annotation(
    title = paste0(
      "CCDC26 differential interaction region — ",
      "16 lost loops, FDR < 0.05"
    )
  )

ggsave(
  "output/figure7/Figure7H_CCDC26_locus_tracks.pdf",
  p,
  width = 8.3,
  height = 9,
  device = cairo_pdf
)

ggsave(
  "output/figure7/Figure7H_CCDC26_locus_tracks.png",
  p,
  width = 8.3,
  height = 9,
  dpi = 220,
  bg = "white"
)

cat("Loops:", nrow(loops), "\n")
cat("H3K27ac down intervals:", sum(h3$feature == "H3K27ac down"), "\n")
cat("H3K27ac up intervals:", sum(h3$feature == "H3K27ac up"), "\n")
cat("Genes:", paste(gene_span$gene_name, collapse = ", "), "\n")
cat("Done.\n")
