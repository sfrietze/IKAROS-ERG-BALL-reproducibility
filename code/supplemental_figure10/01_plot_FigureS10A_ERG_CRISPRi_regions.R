#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(ggplot2)
  library(patchwork)
  library(IKdata)
})

## ============================================================
## CONFIGURATION
## ============================================================

target_gene <- "ERG"

args <- commandArgs(trailingOnly = TRUE)
region_name <- if (length(args)) args[1] else "intron3"

if (!region_name %in% c("intron3", "intron1")) {
  stop("Use: intron3 or intron1")
}

region_cfg <- list(
  intron3 = list(
    start = 38403500L,
    end = 38405500L,
    label = "ERG intron 3",
    guides = data.table(
      guide = c("ERG-g3", "ERG-g4", "ERG-g5"),
      start = c(38404409L, 38404425L, 38404504L),
      end = c(38404428L, 38404444L, 38404523L)
    )
  ),
  intron1 = list(
    start = 38488000L,
    end = 38490000L,
    label = "ERG intron 1",
    guides = data.table(
      guide = c("ERG-g6", "ERG-g7"),
      start = c(38489022L, 38489079L),
      end = c(38489041L, 38489098L)
    )
  )
)

cfg <- region_cfg[[region_name]]

bin_width <- 10L

sc_atac_dir <- "data/figure3/developmental_scATAC"
sc_color_file <- "data/figure3/developmental_scATAC/sc_cell_type_colors.txt"

cell_type_order <- c(
  "HSC",
  "CLP",
  "Pro_B",
  "Pre_Bl",
  "Pre_Bs",
  "Immature_B"
)

cell_type_labels <- c(
  HSC = "HSC",
  CLP = "CLP",
  Pro_B = "Pro-B",
  Pre_Bl = "Pre-B large",
  Pre_Bs = "Pre-B small",
  Immature_B = "Immature B"
)

loop_file <-
  "output/figure7/source_data/ERG_full_plot_significant_H3K27ac_HiChIP_loops.tsv"

histone_sig_file <-
  "output/figure6/source_data/ERG_canonical_significant_histone_regions.tsv"

bw <- list(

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

  ATAC_CON =
    "data/figure3/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw",
  ATAC_IK1 =
    "data/figure3/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw",

  H3K27ac_CON =
    "data/figure7/tracks/H3K27ac_CON.rpkm.bw",
  H3K27ac_IK1 =
    "data/figure7/tracks/H3K27ac_IK1.rpkm.bw",

  H3K27me3_CON =
    "data/figure7/tracks/histone_marks/H3K27me3_CON.rpkm.bw",
  H3K27me3_IK1 =
    "data/figure7/tracks/histone_marks/H3K27me3_IK1.rpkm.bw",

  H3K4me1_CON =
    "data/figure7/tracks/histone_marks/H3K4me1_CON.bw",
  H3K4me1_IK1 =
    "data/figure7/tracks/histone_marks/H3K4me1_IK1.bw",

  H3K4me3_CON =
    "data/figure7/tracks/histone_marks/H3K4me3_CON.bw",
  H3K4me3_IK1 =
    "data/figure7/tracks/histone_marks/H3K4me3_IK1.bw",

  H3K9me3_CON =
    "data/figure7/tracks/histone_marks/H3K9me3_CON.bw",
  H3K9me3_IK1 =
    "data/figure7/tracks/histone_marks/H3K9me3_IK1.bw",

  RNA_CON =
    "data/figure3/rna_bigwig/MXP5_GFP_merged.rpkm.reverse.bw",
  RNA_IK1 =
    "data/figure3/rna_bigwig/MXP5_IK_merged.rpkm.reverse.bw"
)

required <- c(
  loop_file,
  histone_sig_file,
  unlist(bw)
)

missing <- required[
  !file.exists(required)
]

if (length(missing)) {
  stop(
    "Missing inputs:\n",
    paste(missing, collapse = "\n")
  )
}

## ============================================================
## ERG ANNOTATION
## ============================================================

ex_all <- IKdata::rna.reference(
  feature.type = "exon"
)

target_gr <- ex_all[
  !is.na(ex_all$gene_name) &
    ex_all$gene_name == target_gene
]

if (!length(target_gr)) {
  stop("ERG not found in IKdata annotation")
}

target_range <- range(
  target_gr,
  ignore.strand = TRUE
)

region_chr <- as.character(
  seqnames(target_range)
)[1]

gene_start <- start(target_range)
gene_end <- end(target_range)

target_strand <- as.character(
  unique(strand(target_gr))
)[1]

target_tss <- if (
  target_strand == "-"
) {
  gene_end
} else {
  gene_start
}

region_start <- cfg$start
region_end <- cfg$end

region_gr <- GRanges(
  region_chr,
  IRanges(
    region_start,
    region_end
  )
)

cat(
  "\n============================================\n",
  "ERG INTEGRATED LOCUS\n",
  "============================================\n",
  region_chr, ":",
  region_start, "-",
  region_end, "\n",
  "ERG: ",
  gene_start, "-",
  gene_end, "\n",
  "Strand: ",
  target_strand, "\n",
  "TSS: ",
  target_tss, "\n",
  sep = ""
)

## ============================================================
## X SCALE
## ============================================================

make_xscale <- function() {

  scale_x_continuous(
    limits = c(
      region_start,
      region_end
    ),
    expand = c(0, 0),
    labels = function(x) {
      sprintf(
        "%.2f",
        x / 1e6
      )
    }
  )
}

## ============================================================
## BINS
## ============================================================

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

## ============================================================
## BIGWIG IMPORT
## ============================================================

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
      score =
        sum(score * weight) /
        sum(weight)
    ),
    by = bin
  ]

  out[
    tmp$bin,
    score := tmp$score
  ]

  out
}

average_bw_region <- function(
  path1,
  path2
) {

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

## ============================================================
## SIGNAL PLOT
## ============================================================

safe_ymax <- function(...) {

  y <- max(
    c(...),
    na.rm = TRUE
  )

  if (
    !is.finite(y) ||
      y <= 0
  ) {
    return(1)
  }

  y
}

make_signal_plot <- function(
  con_dt,
  ik1_dt,
  label,
  sig_dt = NULL
) {

  con_dt <- copy(con_dt)
  ik1_dt <- copy(ik1_dt)

  con_dt[, score_plot :=
    frollmean(
      score,
      n = 3,
      align = "center",
      fill = NA_real_
    )
  ]

  ik1_dt[, score_plot :=
    frollmean(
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

  ymax <- safe_ymax(
    con_dt$score_plot,
    ik1_dt$score_plot
  )

  p <- ggplot()

  if (
    !is.null(sig_dt) &&
      nrow(sig_dt)
  ) {

    p <- p +
      geom_rect(
        data = sig_dt,
        aes(
          xmin = pmax(
            start,
            region_start
          ),
          xmax = pmin(
            end,
            region_end
          ),
          ymin = -Inf,
          ymax = Inf
        ),
        inherit.aes = FALSE,
        fill = "grey80",
        alpha = 0.35
      )
  }

  p +
    geom_area(
      data = con_dt,
      aes(
        x = (start + end) / 2,
        y = score_plot
      ),
      fill = "grey75",
      alpha = 0.50,
      linewidth = 0
    ) +
    geom_line(
      data = con_dt,
      aes(
        x = (start + end) / 2,
        y = score_plot
      ),
      color = "grey35",
      linewidth = 0.28
    ) +
    geom_area(
      data = ik1_dt,
      aes(
        x = (start + end) / 2,
        y = score_plot
      ),
      fill = "#b2182b",
      alpha = 0.22,
      linewidth = 0
    ) +
    geom_line(
      data = ik1_dt,
      aes(
        x = (start + end) / 2,
        y = score_plot
      ),
      color = "#b2182b",
      linewidth = 0.35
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
    theme_classic(
      base_size = 8
    ) +
    theme(
      axis.title.y =
        element_text(
          size = 7,
          margin = margin(r = 4)
        ),
      axis.text.y =
        element_text(size = 6),
      axis.text.x =
        element_blank(),
      axis.ticks.x =
        element_blank(),
      axis.line.x =
        element_blank(),
      plot.margin =
        margin(
          0.5,
          4,
          0.5,
          4
        )
    )
}


## ============================================================
## DIFFERENTIAL LOOPS
## ============================================================

loops <- fread(
  loop_file
)

loops[, `:=`(
  x1 = (start1 + end1) / 2,
  x2 = (start2 + end2) / 2
)]

make_arc_data <- function(dt) {

  x <- dt[
    chr1 == region_chr &
      chr2 == region_chr &
      (
        (
          x1 >= region_start &
          x1 <= region_end
        ) |
        (
          x2 >= region_start &
          x2 <= region_end
        )
      )
  ]

  if (!nrow(x)) {
    return(data.table())
  }

  rbindlist(
    lapply(
      seq_len(nrow(x)),
      function(i) {

        a <- min(
          x$x1[i],
          x$x2[i]
        )

        b <- max(
          x$x1[i],
          x$x2[i]
        )

        theta <- seq(
          0,
          pi,
          length.out = 100
        )

        data.table(
          loop_id = x$loop_id[i],
          direction = x$direction[i],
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
}

arc_dt <- make_arc_data(
  loops
)

if (nrow(arc_dt)) {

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
      linewidth = 0.65
    ) +
    scale_colour_manual(
      values = c(
        Loss = "#2166ac",
        Gain = "#b2182b"
      ),
      guide = "none"
    ) +
    make_xscale() +
    labs(
      x = NULL,
      y = "H3K27ac\nHiChIP"
    ) +
    theme_classic(
      base_size = 8
    ) +
    theme(
      axis.title.y =
        element_text(size = 7),
      axis.text.y =
        element_blank(),
      axis.ticks.y =
        element_blank(),
      axis.line.y =
        element_blank(),
      axis.text.x =
        element_blank(),
      axis.ticks.x =
        element_blank(),
      axis.line.x =
        element_blank()
    )

} else {

  p_loops <-
    ggplot() +
    make_xscale() +
    theme_void()
}

## ============================================================
## DIFFERENTIAL HISTONE REGIONS
## ============================================================

hist_sig <- fread(
  histone_sig_file
)

h3k27ac_sig <- hist_sig[
  mark == "H3K27ac"
]

h3k27me3_sig <- hist_sig[
  mark == "H3K27me3"
]

## ============================================================
## LOAD SIGNAL
## ============================================================

cat("\nLoading bigWigs...\n")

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

atac_con <- bin_bw_region(
  bw$ATAC_CON
)

atac_ik1 <- bin_bw_region(
  bw$ATAC_IK1
)

h3k27ac_con <- bin_bw_region(
  bw$H3K27ac_CON
)

h3k27ac_ik1 <- bin_bw_region(
  bw$H3K27ac_IK1
)

h3k27me3_con <- bin_bw_region(
  bw$H3K27me3_CON
)

h3k27me3_ik1 <- bin_bw_region(
  bw$H3K27me3_IK1
)

h3k4me1_con <- bin_bw_region(
  bw$H3K4me1_CON
)

h3k4me1_ik1 <- bin_bw_region(
  bw$H3K4me1_IK1
)

h3k4me3_con <- bin_bw_region(
  bw$H3K4me3_CON
)

h3k4me3_ik1 <- bin_bw_region(
  bw$H3K4me3_IK1
)

h3k9me3_con <- bin_bw_region(
  bw$H3K9me3_CON
)

h3k9me3_ik1 <- bin_bw_region(
  bw$H3K9me3_IK1
)

rna_con <- bin_bw_region(
  bw$RNA_CON
)

rna_ik1 <- bin_bw_region(
  bw$RNA_IK1
)

## RNA reverse-strand bigWigs can contain negative scores.
## Plot magnitude for the locus profile.
rna_con[, score := abs(score)]
rna_ik1[, score := abs(score)]

## ============================================================
## MAKE SIGNAL TRACKS
## ============================================================

p_ikaros <- make_signal_plot(
  ikaros_con,
  ikaros_ik1,
  "IKAROS"
)

p_erg <- make_signal_plot(
  erg_con,
  erg_ik1,
  "ERG"
)

p_atac <- make_signal_plot(
  atac_con,
  atac_ik1,
  "ATAC-seq"
)

p_h3k27ac <- make_signal_plot(
  h3k27ac_con,
  h3k27ac_ik1,
  "H3K27ac",
  h3k27ac_sig
)

p_h3k27me3 <- make_signal_plot(
  h3k27me3_con,
  h3k27me3_ik1,
  "H3K27me3",
  h3k27me3_sig
)

p_h3k4me1 <- make_signal_plot(
  h3k4me1_con,
  h3k4me1_ik1,
  "H3K4me1"
)

p_h3k4me3 <- make_signal_plot(
  h3k4me3_con,
  h3k4me3_ik1,
  "H3K4me3"
)

p_h3k9me3 <- make_signal_plot(
  h3k9me3_con,
  h3k9me3_ik1,
  "H3K9me3"
)

p_rna <- make_signal_plot(
  rna_con,
  rna_ik1,
  "RNA-seq"
)

## ============================================================
## DEVELOPMENTAL scATAC
## ============================================================

sc_atac_files <- setNames(
  file.path(
    sc_atac_dir,
    paste0(cell_type_order, ".bw")
  ),
  cell_type_order
)

missing_sc <- sc_atac_files[!file.exists(sc_atac_files)]

if (length(missing_sc)) {
  stop(
    "Missing developmental scATAC bigWig(s):\n",
    paste(missing_sc, collapse = "\n")
  )
}

sc_atac_dt <- rbindlist(
  lapply(
    names(sc_atac_files),
    function(ct) {
      x <- bin_bw_region(sc_atac_files[[ct]])
      x[, cell_type := ct]
      x
    }
  )
)

sc_atac_dt[
  ,
  cell_type := factor(
    cell_type,
    levels = cell_type_order
  )
]

sc_atac_dt[, mid := (start + end) / 2]

p_sc_atac <- ggplot(
  sc_atac_dt,
  aes(x = mid, y = score)
) +
  geom_area() +
  facet_wrap(
    ~cell_type,
    ncol = 1,
    scales = "fixed",
    labeller = as_labeller(cell_type_labels)
  ) +
  scale_x_continuous(
    limits = c(region_start, region_end),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = "Normal BM scATAC"
  ) +
  theme_classic(base_size = 8) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(hjust = 0),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

## ============================================================
## CRISPRi sgRNAs
## ============================================================

guide_dt <- copy(cfg$guides)

guide_dt[
  ,
  y := rev(seq_len(.N))
]

p_guides <- ggplot() +
  geom_segment(
    data = guide_dt,
    aes(
      x = start,
      xend = end,
      y = y,
      yend = y
    ),
    linewidth = 3
  ) +
  geom_text(
    data = guide_dt,
    aes(
      x = (start + end) / 2,
      y = y + 0.22,
      label = guide
    ),
    size = 3
  ) +
  scale_x_continuous(
    limits = c(region_start, region_end),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0.5, max(guide_dt$y) + 0.7),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = "CRISPRi sgRNA"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

## ============================================================
## GENE MODELS
## ============================================================

ex_local <- ex_all[
  as.character(
    seqnames(ex_all)
  ) == region_chr &
    end(ex_all) >= region_start &
    start(ex_all) <= region_end &
    !is.na(ex_all$gene_name)
]

gene_dt <- as.data.table(
  as.data.frame(
    ex_local
  )
)

gene_span <- gene_dt[
  ,
  .(
    gene_start = max(
      min(start),
      region_start
    ),
    gene_end = min(
      max(end),
      region_end
    ),
    strand =
      as.character(
        strand[1]
      )
  ),
  by = gene_name
][
  order(gene_start)
]

gene_span[
  ,
  highlight :=
    gene_name == target_gene
]

gene_span[
  ,
  y := seq_len(.N)
]

gene_span[, `:=`(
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
      length =
        grid::unit(
          0.045,
          "in"
        ),
      type = "closed"
    )
  ) +

  scale_linewidth_manual(
    values = c(
      `FALSE` = 0.25,
      `TRUE` = 0.75
    ),
    guide = "none"
  ) +

  geom_rect(
    data = gene_dt,
    aes(
      xmin = pmax(
        start,
        region_start
      ),
      xmax = pmin(
        end,
        region_end
      ),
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
    data = gene_span,
    aes(
      x =
        (
          gene_start +
            gene_end
        ) / 2,
      y = y + 0.35,
      label = gene_name,
      fontface =
        ifelse(
          highlight,
          "bold.italic",
          "italic"
        )
    ),
    size = 2.5,
    check_overlap = TRUE
  ) +

  geom_vline(
    xintercept = target_tss,
    linetype = "dashed",
    linewidth = 0.35
  ) +

  make_xscale() +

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

  theme_classic(
    base_size = 8
  ) +

  theme(
    axis.text.y =
      element_blank(),
    axis.ticks.y =
      element_blank(),
    axis.line.y =
      element_blank()
  )

## ============================================================
## ASSEMBLE
## ============================================================

p <- (
  p_guides /
  p_ikaros /
  p_erg /
  p_atac /
  p_h3k27ac /
  p_h3k27me3 /
  p_rna /
  p_sc_atac
) +
  plot_layout(
    heights = c(
      0.75,  # sgRNAs
      0.85,  # IKAROS
      0.85,  # ERG
      0.85,  # ATAC
      0.90,  # H3K27ac
      0.90,  # H3K27me3
      0.85,  # RNA-seq
      3.20   # developmental scATAC
    )
  ) +
  plot_annotation(
    title = cfg$label
  )

## ============================================================
## SAVE
## ============================================================

outdir <- "output/supplemental_figure10/S10A_ERG_CRISPRi_regions"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

pdf_file <- file.path(
  outdir,
  paste0(
    "S10A_ERG_CRISPRi_",
    region_name,
    ".pdf"
  )
)

png_file <- file.path(
  outdir,
  paste0(
    "S10A_ERG_CRISPRi_",
    region_name,
    ".png"
  )
)

ggsave(
  pdf_file,
  p,
  width = 7.5,
  height = 11
)

ggsave(
  png_file,
  p,
  width = 7.5,
  height = 11,
  dpi = 300
)

cat(
  "\nSaved:\n",
  pdf_file, "\n",
  png_file, "\n"
)
