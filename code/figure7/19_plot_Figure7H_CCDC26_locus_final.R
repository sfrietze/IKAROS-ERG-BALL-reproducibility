suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(ggplot2)
  library(patchwork)
  library(IKdata)
})

region_chr <- "chr8"
region_start <- 129350000L
region_end <- 129750000L
domain_start <- 129410000L
domain_end <- 129690000L
bin_width <- 250L

loop_file <- paste0(
  "output/figure7/source_data/",
  "Figure7H_CCDC26_differential_domain_loops.tsv"
)

h3_down_file <- "data/figure5/regions/H3K27ac_down_centered.bed"
h3_up_file <- "data/figure5/regions/H3K27ac_up_centered.bed"

bw <- list(
  H3K27ac_CON = "data/figure7/tracks/H3K27ac_CON.rpkm.bw",
  H3K27ac_IK1 = "data/figure7/tracks/H3K27ac_IK1.rpkm.bw",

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

  ATAC_CON = "data/atac/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw",
  ATAC_IK1 = "data/atac/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw"
)

missing_files <- unlist(bw)[!file.exists(unlist(bw))]
if (length(missing_files)) {
  stop(
    "Missing input files:\n",
    paste(missing_files, collapse = "\n")
  )
}

qgr <- GRanges(
  region_chr,
  IRanges(region_start, region_end)
)

bins <- GRanges(
  region_chr,
  IRanges(
    start = seq(region_start, region_end, by = bin_width),
    end = pmin(
      seq(region_start, region_end, by = bin_width) + bin_width - 1L,
      region_end
    )
  )
)

bin_bw <- function(path) {
  gr <- import(path, which = qgr)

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

  ov_start <- pmax(start(bins)[q], start(gr)[s])
  ov_end <- pmin(end(bins)[q], end(gr)[s])
  ov_width <- pmax(0, ov_end - ov_start + 1)

  z <- data.table(
    bin = q,
    score = as.numeric(mcols(gr)$score[s]),
    weight = ov_width
  )

  z <- z[
    is.finite(score) & weight > 0,
    .(
      score = sum(score * weight) / sum(weight)
    ),
    by = bin
  ]

  out[z$bin, score := z$score]
  out
}

average_bw <- function(path1, path2) {
  x1 <- bin_bw(path1)
  x2 <- bin_bw(path2)

  data.table(
    start = x1$start,
    end = x1$end,
    score = rowMeans(
      cbind(x1$score, x2$score),
      na.rm = TRUE
    )
  )
}

shared_ymax <- function(a, b) {
  x <- c(a$score, b$score)
  x <- x[is.finite(x)]

  if (!length(x)) {
    return(1)
  }

  ymax <- as.numeric(
    quantile(
      x,
      probs = 0.995,
      names = FALSE,
      na.rm = TRUE
    )
  )

  if (!is.finite(ymax) || ymax <= 0) {
    ymax <- max(x, na.rm = TRUE)
  }

  ymax
}

xscale <- scale_x_continuous(
  limits = c(region_start, region_end),
  expand = c(0, 0),
  breaks = seq(region_start, region_end, by = 100000),
  labels = function(x) sprintf("%.2f", x / 1e6)
)

signal_plot <- function(
  dt,
  label,
  ymax,
  fill_colour,
  show_x = FALSE
) {
  ggplot(
    dt,
    aes(
      x = (start + end) / 2,
      y = pmin(score, ymax)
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
      x = if (show_x) "chr8 position (Mb)" else NULL,
      y = label
    ) +
    theme_classic(base_size = 8.5) +
    theme(
      axis.title.y = element_text(
        size = 7.5,
        angle = 90,
        margin = margin(r = 4)
      ),
      axis.text.y = element_text(size = 6.5),
      axis.ticks.y = element_line(linewidth = 0.25),
      axis.line.y = element_line(linewidth = 0.3),
      axis.text.x = if (show_x) element_text(size = 7.5) else element_blank(),
      axis.ticks.x = if (show_x) element_line(linewidth = 0.25) else element_blank(),
      axis.line.x = if (show_x) element_line(linewidth = 0.3) else element_blank(),
      plot.margin = margin(0.5, 4, 0.5, 4)
    )
}

loops <- fread(loop_file)

stopifnot(
  nrow(loops) == 16L,
  all(loops$direction == "Loss")
)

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
    colour = "#377eb8",
    linewidth = 0.55
  ) +
  annotate(
    "segment",
    x = domain_start,
    xend = domain_end,
    y = 0,
    yend = 0,
    linewidth = 2.4
  ) +
  xscale +
  labs(
    x = NULL,
    y = "Differential\nloops"
  ) +
  theme_classic(base_size = 8.5) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title.y = element_text(
      size = 7.5,
      margin = margin(r = 4)
    ),
    plot.margin = margin(1, 4, 1, 4)
  )

read_bed3 <- function(path, label) {
  x <- fread(path, header = FALSE)
  setnames(x, 1:3, c("seqnames", "start", "end"))

  x[
    seqnames %chin% region_chr &
      end >= region_start &
      start <= region_end,
    .(
      start = pmax(start, region_start),
      end = pmin(end, region_end),
      feature = label
    )
  ]
}

h3 <- rbind(
  read_bed3(h3_down_file, "down"),
  read_bed3(h3_up_file, "up")
)

h3[
  ,
  y := fifelse(feature == "down", 1, 2)
]

p_h3_diff <- ggplot(h3) +
  geom_segment(
    aes(
      x = start,
      xend = end,
      y = y,
      yend = y,
      colour = feature
    ),
    linewidth = 3.2,
    lineend = "butt"
  ) +
  scale_colour_manual(
    values = c(
      down = "#2c7fb8",
      up = "#d7301f"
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
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.text.x = element_blank(),
    plot.margin = margin(0, 4, 0, 4)
  )

h3_con <- bin_bw(bw$H3K27ac_CON)
h3_ik1 <- bin_bw(bw$H3K27ac_IK1)

ctcf_con <- average_bw(
  bw$CTCF_CON_1,
  bw$CTCF_CON_2
)

ctcf_ik1 <- average_bw(
  bw$CTCF_IK1_1,
  bw$CTCF_IK1_2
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

atac_con <- bin_bw(bw$ATAC_CON)
atac_ik1 <- bin_bw(bw$ATAC_IK1)

h3_ymax <- 180
ikaros_ymax <- 80
erg_ymax <- 50
ctcf_ymax <- 40
atac_ymax <- max(
  c(atac_con$score, atac_ik1$score),
  na.rm = TRUE
)

if (!is.finite(atac_ymax) || atac_ymax <= 0) {
  atac_ymax <- 1
}

p_h3_con <- signal_plot(
  h3_con,
  "H3K27ac\nCON",
  h3_ymax,
  "#b2182b"
)

p_h3_ik1 <- signal_plot(
  h3_ik1,
  "H3K27ac\nIK1",
  h3_ymax,
  "#ef8a62"
)

p_ikaros_con <- signal_plot(
  ikaros_con,
  "IKAROS\nCON",
  ikaros_ymax,
  "#2166ac"
)

p_ikaros_ik1 <- signal_plot(
  ikaros_ik1,
  "IKAROS\nIK1",
  ikaros_ymax,
  "#67a9cf"
)

p_erg_con <- signal_plot(
  erg_con,
  "ERG\nCON",
  erg_ymax,
  "#1b7837"
)

p_erg_ik1 <- signal_plot(
  erg_ik1,
  "ERG\nIK1",
  erg_ymax,
  "#5aae61"
)

p_ctcf_con <- signal_plot(
  ctcf_con,
  "CTCF\nCON",
  ctcf_ymax,
  "#4d4d4d"
)

p_ctcf_ik1 <- signal_plot(
  ctcf_ik1,
  "CTCF\nIK1",
  ctcf_ymax,
  "#969696"
)

p_atac_con <- signal_plot(
  atac_con,
  "ATAC\nCON",
  atac_ymax,
  "#756bb1"
)

p_atac_ik1 <- signal_plot(
  atac_ik1,
  "ATAC\nIK1",
  atac_ymax,
  "#bcbddc"
)

ex <- IKdata::rna.reference(feature.type = "exon")

ex <- ex[
  as.character(seqnames(ex)) == region_chr &
    end(ex) >= region_start &
    start(ex) <= region_end
]

gene_dt <- as.data.table(
  as.data.frame(ex)
)[
  !is.na(gene_name)
]

gene_span <- gene_dt[
  ,
  .(
    gene_start = min(start),
    gene_end = max(end)
  ),
  by = gene_name
][order(gene_start)]

gene_span[
  ,
  y := seq_len(.N)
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
      x = gene_start,
      xend = gene_end,
      y = y,
      yend = y
    ),
    linewidth = 0.45
  ) +
  geom_rect(
    data = gene_dt,
    aes(
      xmin = pmax(start, region_start),
      xmax = pmin(end, region_end),
      ymin = y - 0.18,
      ymax = y + 0.18
    )
  ) +
  geom_text(
    data = gene_span,
    aes(
      x = pmax(
        pmin(
          (gene_start + gene_end) / 2,
          region_end - 10000
        ),
        region_start + 10000
      ),
      y = y + 0.32,
      label = gene_name
    ),
    fontface = "italic",
    size = 2.7,
    check_overlap = TRUE
  ) +
  xscale +
  scale_y_continuous(
    limits = c(
      0.5,
      max(gene_span$y) + 0.7
    )
  ) +
  labs(
    x = "chr8 position (Mb)",
    y = "Genes"
  ) +
  theme_classic(base_size = 8.5) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.title.y = element_text(
      size = 7.5,
      margin = margin(r = 4)
    ),
    axis.text.x = element_text(size = 7.5),
    plot.margin = margin(1, 4, 1, 4)
  )

p <- (
  p_loops /
  p_h3_diff /
  p_h3_con /
  p_h3_ik1 /
  p_ikaros_con /
  p_ikaros_ik1 /
  p_erg_con /
  p_erg_ik1 /
  p_ctcf_con /
  p_ctcf_ik1 /
  p_atac_con /
  p_atac_ik1 /
  p_gene
) +
  plot_layout(
    heights = c(
      2.6,
      0.65,
      0.75,
      0.75,
      0.70,
      0.70,
      0.70,
      0.70,
      0.70,
      0.70,
      0.80,
      0.80,
      1.25
    )
  ) +
  plot_annotation(
    title = "CCDC26 differential interaction region — 16 lost loops, FDR < 0.05"
  )

dir.create(
  "output/figure7/source_data",
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  "output/figure7/Figure7H_CCDC26_locus_final.pdf",
  p,
  width = 8.2,
  height = 10.3,
  device = cairo_pdf
)

ggsave(
  "output/figure7/Figure7H_CCDC26_locus_final.png",
  p,
  width = 8.2,
  height = 10.3,
  dpi = 220,
  bg = "white"
)

track_data <- rbindlist(
  list(
    h3_con[, assay := "H3K27ac_CON"],
    h3_ik1[, assay := "H3K27ac_IK1"],
    ikaros_con[, assay := "IKAROS_CON"],
    ikaros_ik1[, assay := "IKAROS_IK1"],
    erg_con[, assay := "ERG_CON"],
    erg_ik1[, assay := "ERG_IK1"],
    ctcf_con[, assay := "CTCF_CON"],
    ctcf_ik1[, assay := "CTCF_IK1"],
    atac_con[, assay := "ATAC_CON"],
    atac_ik1[, assay := "ATAC_IK1"]
  ),
  use.names = TRUE
)

fwrite(
  track_data,
  "output/figure7/source_data/Figure7H_CCDC26_binned_signal_tracks.tsv.gz",
  sep = "\t"
)

fwrite(
  gene_span,
  "output/figure7/source_data/Figure7H_CCDC26_gene_spans.tsv",
  sep = "\t"
)

cat("Loops:", nrow(loops), "\n")
cat("H3K27ac differential intervals:", nrow(h3), "\n")
cat("Signal bin width:", bin_width, "bp\n")
cat("Genes:", paste(gene_span$gene_name, collapse = ", "), "\n")
cat("Done.\n")
