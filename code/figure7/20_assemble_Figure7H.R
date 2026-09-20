suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(dthic)
  library(ggplot2)
  library(patchwork)
  library(IKdata)
})

source(
  "code/figure7/19_plot_Figure7H_CCDC26_locus_final.R",
  local = TRUE
)

p_locus <- p

hic_file <- Sys.getenv(
  "HICHIP_POOLED_Z_RDS",
  unset = paste0(
    "/slipstream/home/joeboyd/",
    "R_workspace.combined/IKdata.big_data/HiChIP/",
    "withRound2.n_160000000.seed_0.hic_mats_pooled_z.Rds"
  )
)

if (!file.exists(hic_file)) {
  stop("Missing HiChIP matrix: ", hic_file)
}

hic <- readRDS(hic_file)

mat_ctrl <- hic$CTRL_pooled
mat_ik1 <- hic$IK1_pooled

ctrl <- as.data.table(mat_ctrl@hic_2d)[
  ,
  .(
    i,
    j,
    val_ctrl = val
  )
]

ik1 <- as.data.table(mat_ik1@hic_2d)[
  ,
  .(
    i,
    j,
    val_ik1 = val
  )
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
mat_diff@hic_2d <- matched[
  ,
  .(
    i,
    j,
    val
  )
]

broad_gr <- GRanges(
  "chr8",
  IRanges(
    start = 127000000L,
    end = 130000000L
  )
)

p_broad <- suppressMessages(
  dthic::add_matrix_plot(
    mat_diff,
    qgr = broad_gr,
    max_dist = width(broad_gr),
    fill_limits = c(-2, 2),
    show_insulation_range = FALSE,
    show_min = FALSE
  )
)

if (length(p_broad$layers)) {
  p_broad$layers[[1]]$aes_params$colour <- NA
}

p_broad <- suppressMessages(
  p_broad +
    scale_fill_gradient2(
      low = "#2166ac",
      mid = "white",
      high = "#b2182b",
      midpoint = 0,
      limits = c(-2, 2),
      name = expression(Delta~"z-score")
    )
)

p_broad <- p_broad +
  annotate(
    "segment",
    x = 129350000,
    xend = 129750000,
    y = 50000,
    yend = 50000,
    linewidth = 2.0,
    colour = "black"
  ) +
  annotate(
    "text",
    x = 129550000,
    y = 130000,
    label = "CCDC26 zoom",
    size = 3
  ) +
  labs(
    x = NULL,
    y = "IK1 - CON",
    title = "chr8:127–130 Mb H3K27ac HiChIP contact change"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(
      size = 10,
      face = "bold"
    ),
    axis.title.y = element_text(size = 8),
    axis.text = element_text(size = 7),
    legend.position = "right",
    plot.margin = margin(4, 5, 2, 5)
  )

ccdc26_gr <- GRanges(
  "chr8",
  IRanges(
    start = 129350000L,
    end = 129750000L
  )
)

p_zoom <- suppressMessages(
  dthic::add_matrix_plot(
    mat_diff,
    qgr = ccdc26_gr,
    max_dist = width(ccdc26_gr),
    fill_limits = c(-2, 2),
    show_insulation_range = FALSE,
    show_min = FALSE
  )
)

if (length(p_zoom$layers)) {
  p_zoom$layers[[1]]$aes_params$colour <- NA
}

p_zoom <- suppressMessages(
  p_zoom +
    scale_fill_gradient2(
      low = "#2166ac",
      mid = "white",
      high = "#b2182b",
      midpoint = 0,
      limits = c(-2, 2),
      name = expression(Delta~"z-score")
    )
)

p_zoom <- p_zoom +
  labs(
    x = NULL,
    y = "IK1 - CON",
    title = "CCDC26 region: chr8:129.35–129.75 Mb"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(
      size = 9,
      face = "bold"
    ),
    axis.title.y = element_text(size = 8),
    axis.text = element_text(size = 7),
    legend.position = "right",
    plot.margin = margin(2, 5, 2, 5)
  )

exons_all <- IKdata::rna.reference(
  feature.type = "exon"
)

make_gene_track <- function(
  region_start,
  region_end,
  highlight_genes,
  label_all = FALSE
) {
  ex <- exons_all[
    as.character(seqnames(exons_all)) == "chr8" &
      end(exons_all) >= region_start &
      start(exons_all) <= region_end
  ]

  dt <- as.data.table(
    as.data.frame(ex)
  )[
    !is.na(gene_name)
  ]

  spans <- dt[
    ,
    .(
      gene_start = max(min(start), region_start),
      gene_end = min(max(end), region_end)
    ),
    by = gene_name
  ][
    gene_end >= gene_start
  ][
    order(gene_start, gene_end)
  ]

  spans[
    ,
    highlight := gene_name %chin% highlight_genes
  ]

  if (!nrow(spans)) {
    stop(
      "No genes found in chr8:",
      region_start,
      "-",
      region_end
    )
  }

  # Greedy lane assignment keeps overlapping genes readable.
  lane_ends <- numeric()
  spans[, lane := NA_integer_]

  for (i in seq_len(nrow(spans))) {
    available <- which(
      lane_ends < spans$gene_start[i]
    )

    if (length(available)) {
      lane <- available[1]
      lane_ends[lane] <- spans$gene_end[i]
    } else {
      lane <- length(lane_ends) + 1L
      lane_ends[lane] <- spans$gene_end[i]
    }

    spans$lane[i] <- lane
  }

  dt <- merge(
    dt,
    spans[
      ,
      .(
        gene_name,
        lane,
        highlight
      )
    ],
    by = "gene_name"
  )

  dt[
    ,
    `:=`(
      plot_start = pmax(start, region_start),
      plot_end = pmin(end, region_end)
    )
  ]

  labels <- if (label_all) {
    spans
  } else {
    spans[highlight == TRUE]
  }

  ggplot() +
    geom_segment(
      data = spans,
      aes(
        x = gene_start,
        xend = gene_end,
        y = lane,
        yend = lane,
        linewidth = highlight
      ),
      colour = "grey35"
    ) +
    scale_linewidth_manual(
      values = c(
        `FALSE` = 0.25,
        `TRUE` = 0.8
      ),
      guide = "none"
    ) +
    geom_rect(
      data = dt,
      aes(
        xmin = plot_start,
        xmax = plot_end,
        ymin = lane - 0.15,
        ymax = lane + 0.15,
        fill = highlight
      ),
      colour = NA
    ) +
    scale_fill_manual(
      values = c(
        `FALSE` = "grey65",
        `TRUE` = "black"
      ),
      guide = "none"
    ) +
    geom_text(
      data = labels,
      aes(
        x = (gene_start + gene_end) / 2,
        y = lane + 0.35,
        label = gene_name
      ),
      fontface = "bold.italic",
      size = 2.7,
      check_overlap = TRUE
    ) +
    scale_x_continuous(
      limits = c(
        region_start,
        region_end
      ),
      expand = c(0, 0),
      labels = function(x) {
        sprintf("%.2f", x / 1e6)
      }
    ) +
    scale_y_continuous(
      limits = c(
        0.5,
        max(spans$lane) + 0.7
      ),
      expand = c(0, 0)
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
      axis.title.y = element_text(
        size = 7,
        margin = margin(r = 4)
      ),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank(),
      plot.margin = margin(
        0,
        5,
        1,
        5
      )
    )
}

p_gene_broad <- make_gene_track(
  127000000L,
  130000000L,
  highlight_genes = c(
    "MYC",
    "PVT1",
    "CCDC26"
  ),
  label_all = FALSE
)

p_gene_zoom <- make_gene_track(
  129350000L,
  129750000L,
  highlight_genes = c(
    "CCDC26"
  ),
  label_all = TRUE
)

h3_down_file <- "data/figure5/regions/H3K27ac_down_centered.bed"
h3_up_file <- "data/figure5/regions/H3K27ac_up_centered.bed"

make_h3_diff_track <- function(
  region_start,
  region_end,
  min_display_width
) {
  read_track <- function(path, feature) {
    x <- fread(path, header = FALSE)
    setnames(x, 1:3, c("seqnames", "start", "end"))

    x[
      seqnames %chin% "chr8" &
        end >= region_start &
        start <= region_end,
      .(
        start = pmax(start, region_start),
        end = pmin(end, region_end),
        feature = feature
      )
    ]
  }

  x <- rbind(
    read_track(h3_down_file, "down"),
    read_track(h3_up_file, "up")
  )

  x[, center := (start + end) / 2]
  x[, display_start := pmax(
    center - min_display_width / 2,
    region_start
  )]
  x[, display_end := pmin(
    center + min_display_width / 2,
    region_end
  )]
  x[, y := fifelse(feature == "down", 1, 2)]

  p <- ggplot(x) +
    geom_rect(
      aes(
        xmin = display_start,
        xmax = display_end,
        ymin = y - 0.32,
        ymax = y + 0.32,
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
    scale_x_continuous(
      limits = c(region_start, region_end),
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      breaks = c(1, 2),
      labels = c(
        "H3K27ac down",
        "H3K27ac up"
      ),
      limits = c(0.5, 2.5),
      expand = c(0, 0)
    ) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 8) +
    theme(
      axis.text.y = element_text(size = 7),
      axis.text.x = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      plot.margin = margin(0, 5, 0, 5)
    )

  list(
    plot = p,
    data = x
  )
}

h3_broad <- make_h3_diff_track(
  127000000L,
  130000000L,
  min_display_width = 15000L
)

h3_zoom <- make_h3_diff_track(
  129350000L,
  129750000L,
  min_display_width = 3000L
)

p_h3_broad <- h3_broad$plot
p_h3_zoom <- h3_zoom$plot

cat(
  "Broad H3K27ac:",
  sum(h3_broad$data$feature == "down"), "down,",
  sum(h3_broad$data$feature == "up"), "up\n"
)

cat(
  "Zoom H3K27ac:",
  sum(h3_zoom$data$feature == "down"), "down,",
  sum(h3_zoom$data$feature == "up"), "up\n"
)

p_final <- (
  p_broad /
  p_gene_broad /
  p_h3_broad /
  p_zoom /
  p_gene_zoom /
  p_h3_zoom /
  p_locus
) +
  plot_layout(
    heights = c(
      1.05,
      0.28,
      0.16,
      0.85,
      0.38,
      0.16,
      2.7
    )
  ) +
  plot_annotation(
    tag_levels = "A"
  )

ggsave(
  "output/figure7/Figure7H_final.pdf",
  p_final,
  width = 8.5,
  height = 13,
  device = cairo_pdf
)

ggsave(
  "output/figure7/Figure7H_final.png",
  p_final,
  width = 8.5,
  height = 13,
  dpi = 220,
  bg = "white"
)

broad_bins <- as.data.table(
  mat_diff@hic_1d
)

fwrite(
  matched,
  "output/figure7/source_data/Figure7H_matched_HiChIP_pairs.tsv.gz",
  sep = "\t"
)

cat("HiChIP input:", hic_file, "\n")
cat("Genome-wide matched pairs:", nrow(matched), "\n")
cat("Broad view: chr8:127000000-130000000\n")
cat("CCDC26 zoom: chr8:129350000-129750000\n")
cat("Differential map scale: -2 to +2 z-score\n")
cat("Output: output/figure7/Figure7H_final.pdf\n")
