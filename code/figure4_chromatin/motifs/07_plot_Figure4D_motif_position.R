#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(Biostrings)
  library(GenomicRanges)
  library(ggplot2)
  library(ggseqlogo)
  library(MotifDb)
  library(motifTestR)
  library(patchwork)
  library(rtracklayer)
  library(SummarizedExperiment)
})

GENOME <- BSgenome.Hsapiens.UCSC.hg38

out_dir <- "output/figure4_chromatin/motifs"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ikaros_file <- "data/supplemental_figure3/derived/ct2_pooled_and_tsne.rds"
erg_con_file <- "data/figure4_chromatin/motifs/gr_erg_con.rds"
erg_ik1_file <- "data/figure4_chromatin/motifs/gr_erg_ik1.rds"

required_files <- c(
  ikaros_file,
  erg_con_file,
  erg_ik1_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files)) {
  stop(
    "Missing inputs:\n",
    paste(missing_files, collapse = "\n")
  )
}

ikaros_all <- rowRanges(
  readRDS(ikaros_file)
)

erg_con <- readRDS(erg_con_file)
erg_ik1 <- readRDS(erg_ik1_file)

ikaros_con <- ikaros_all[
  ikaros_all$peak_overlap %in% c(
    "Ctrl",
    "Ctrl & IK1"
  )
]

ikaros_ik1 <- ikaros_all[
  ikaros_all$peak_overlap %in% c(
    "IK1",
    "Ctrl & IK1"
  )
]

peak_sets <- list(
  ERG_CON = erg_con,
  ERG_IK1 = erg_ik1,
  IKAROS_CON = ikaros_con,
  IKAROS_IK1 = ikaros_ik1
)

peak_sets <- lapply(
  peak_sets,
  function(gr) {
    resize(
      gr,
      width = 400,
      fix = "center"
    )
  }
)

peak_sets <- lapply(
  peak_sets,
  trim
)

seq_sets <- lapply(
  peak_sets,
  function(gr) {
    getSeq(
      GENOME,
      gr
    )
  }
)

find_hocomoco_motif <- function(tf, motif_id) {
  x <- MotifDb::query(
    MotifDb::MotifDb,
    tf
  )

  nm <- names(x)

  hit <- which(
    grepl("Hsapiens-HOCOMOCO", nm, fixed = TRUE) &
      grepl(motif_id, nm, fixed = TRUE)
  )

  if (length(hit) != 1L) {
    stop(
      "Expected exactly one human ",
      tf,
      " motif matching ",
      motif_id,
      "; found ",
      length(hit),
      ": ",
      paste(
        nm[hit],
        collapse = ", "
      )
    )
  }

  x[[hit]]
}

erg_pfm <- find_hocomoco_motif(
  "ERG",
  "H11MO.0.A"
)

ikzf1_pfm <- find_hocomoco_motif(
  "IKZF1",
  "H10MO.C"
)

erg_pwm <- as.matrix(erg_pfm)
ikzf1_pwm <- as.matrix(ikzf1_pfm)

get_matches <- function(pwm, seqs, group) {
  x <- motifTestR::getPwmMatches(
    pwm,
    seqs,
    rc = TRUE,
    min_score = "70%",
    best_only = TRUE,
    break_ties = "central"
  )

  x <- as.data.frame(x)
  x$group <- group
  x
}

erg_matches <- do.call(
  rbind,
  Map(
    function(seqs, group) {
      get_matches(
        erg_pwm,
        seqs,
        group
      )
    },
    seq_sets,
    names(seq_sets)
  )
)

ikzf1_matches <- do.call(
  rbind,
  Map(
    function(seqs, group) {
      get_matches(
        ikzf1_pwm,
        seqs,
        group
      )
    },
    seq_sets,
    names(seq_sets)
  )
)

group_order <- c(
  "ERG_CON",
  "ERG_IK1",
  "IKAROS_CON",
  "IKAROS_IK1"
)

group_labels <- c(
  ERG_CON = "ERG CON",
  ERG_IK1 = "ERG IK1",
  IKAROS_CON = "IKAROS CON",
  IKAROS_IK1 = "IKAROS IK1"
)

group_colors <- c(
  ERG_CON = "#F4A582",
  ERG_IK1 = "#B2182B",
  IKAROS_CON = "#92C5DE",
  IKAROS_IK1 = "#2166AC"
)

make_probability_dt <- function(matches, binwidth = 20) {
  matches$group <- factor(
    matches$group,
    levels = group_order
  )

  breaks <- seq(
    -200,
    200,
    by = binwidth
  )

  centers <- head(
    breaks,
    -1
  ) + binwidth / 2

  out <- do.call(
    rbind,
    lapply(
      group_order,
      function(g) {
        d <- matches[
          matches$group == g,
          ,
          drop = FALSE
        ]

        h <- hist(
          d$from_centre,
          breaks = breaks,
          plot = FALSE
        )

        data.frame(
          group = g,
          distance = centers,
          probability = h$counts / sum(h$counts)
        )
      }
    )
  )

  out$group <- factor(
    out$group,
    levels = group_order
  )

  out
}

erg_prob <- make_probability_dt(
  erg_matches,
  binwidth = 20
)

ikzf1_prob <- make_probability_dt(
  ikzf1_matches,
  binwidth = 20
)

plot_probability <- function(dt, show_y = TRUE) {
  p <- ggplot(
    dt,
    aes(
      x = distance,
      y = probability,
      color = group
    )
  ) +
    geom_smooth(
      method = "loess",
      formula = y ~ x,
      se = FALSE,
      span = 0.35,
      linewidth = 1.2
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.7
    ) +
    scale_color_manual(
      values = group_colors,
      breaks = group_order,
      labels = group_labels
    ) +
    scale_x_continuous(
      limits = c(-200, 200),
      breaks = c(-200, 0, 200),
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = if (show_y) "Motif Probability" else NULL,
      color = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(
      axis.line = element_line(
        linewidth = 0.8,
        color = "black"
      ),
      axis.ticks = element_line(
        linewidth = 0.7,
        color = "black"
      ),
      axis.title.y = element_text(
        face = "bold",
        size = 11
      ),
      axis.text = element_text(
        size = 8,
        color = "black"
      ),
      legend.position = "none",
      plot.margin = margin(
        1,
        2,
        1,
        2
      )
    )

  p
}

p_erg <- plot_probability(
  erg_prob,
  show_y = TRUE
)

p_ikzf1 <- plot_probability(
  ikzf1_prob,
  show_y = FALSE
)

make_logo <- function(pfm, title) {
  m <- as.matrix(pfm)

  m <- m[
    c("A", "C", "G", "T"),
    ,
    drop = FALSE
  ]

  ggseqlogo(
    m,
    method = "bits"
  ) +
    labs(
      title = title
    ) +
    theme_void() +
    theme(
      plot.title = element_text(
        size = 9,
        face = "bold",
        hjust = 0.5,
        margin = margin(
          t = 0,
          r = 0,
          b = 1,
          l = 0
        )
      ),
      plot.margin = margin(
        0,
        0,
        0,
        0
      )
    )
}

p_logo_erg <- make_logo(
  erg_pfm,
  "ERG H11MO.0.A"
)

p_logo_ikzf1 <- make_logo(
  ikzf1_pfm,
  "IKZF1 H10MO.C"
)

legend_plot <- ggplot(
  data.frame(
    x = 1,
    y = 1,
    group = factor(
      group_order,
      levels = group_order
    )
  ),
  aes(
    x = x,
    y = y,
    color = group
  )
) +
  geom_point() +
  scale_color_manual(
    values = group_colors,
    breaks = group_order,
    labels = group_labels,
    name = NULL
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        linewidth = 1.5,
        shape = NA
      )
    )
  ) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.text = element_text(
      size = 8
    )
  )

legend <- patchwork::wrap_elements(
  cowplot::get_legend(
    legend_plot
  )
)

top_row <- p_logo_erg + p_logo_ikzf1 +
  plot_layout(
    ncol = 2,
    widths = c(1, 1)
  )

bottom_row <- p_erg + p_ikzf1 + legend +
  plot_layout(
    ncol = 3,
    widths = c(1, 1, 0.9)
  )

final_plot <- top_row / bottom_row +
  plot_layout(
    heights = c(0.42, 1)
  ) +
  plot_annotation(
    caption = "Distance from Peak Center (bp)",
    theme = theme(
      plot.caption = element_text(
        size = 11,
        face = "bold",
        hjust = 0.44,
        margin = margin(
          t = 2
        )
      )
    )
  )

ggsave(
  file.path(
    out_dir,
    "Figure4D_motif_position.pdf"
  ),
  final_plot,
  width = 5.2,
  height = 3.6,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    out_dir,
    "Figure4D_motif_position.png"
  ),
  final_plot,
  width = 5.2,
  height = 3.6,
  units = "in",
  dpi = 300,
  bg = "white"
)

write.table(
  erg_prob,
  file.path(
    out_dir,
    "Figure4D_ERG_motif_probability.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  ikzf1_prob,
  file.path(
    out_dir,
    "Figure4D_IKZF1_motif_probability.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
