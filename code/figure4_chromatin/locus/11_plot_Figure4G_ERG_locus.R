#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(patchwork)
  library(seqsetvis)
  library(ssvTracks)
})

output_dir <- "output/figure4_chromatin/locus"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

main_gr <- GRanges(
  "chr21",
  IRanges(38371790, 38525000)
)

cfg_ikaros <- data.table(
  file = c(
    "data/figure4_chromatin/bigwig/MXP5_GFP_Ikaros.round2_merged.rpkm.bw",
    "data/figure4_chromatin/bigwig/MXP5_IK1_Ikaros_merged.rpkm.bw"
  ),
  sample = c("CON", "IK1")
)

cfg_erg <- data.table(
  file = c(
    "data/figure4_chromatin/bigwig/MXP5_GFP_ERG_merged.rpkm.bw",
    "data/figure4_chromatin/bigwig/MXP5_IK1_ERG_merged.rpkm.bw"
  ),
  sample = c("CON", "IK1")
)

cfg_atac <- data.table(
  file = c(
    "data/figure4_chromatin/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw",
    "data/figure4_chromatin/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw"
  ),
  sample = c("CON", "IK1")
)

cfg_rna <- data.table(
  file = c(
    "data/figure4_chromatin/rna_bigwig/MXP5_GFP_merged.rpkm.reverse.bw",
    "data/figure4_chromatin/rna_bigwig/MXP5_IK_merged.rpkm.reverse.bw"
  ),
  sample = c("CON", "IK1")
)

gtf_file <- "data/figure4_chromatin/annotation/gencode.v36.annotation.gtf"

sc_atac_dir <- "data/figure4_chromatin/developmental_scATAC"

sc_color_file <- "data/figure4_chromatin/developmental_scATAC/sc_cell_type_colors.txt"

required_files <- c(
  cfg_ikaros$file,
  cfg_erg$file,
  cfg_atac$file,
  cfg_rna$file,
  gtf_file,
  sc_color_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files)) {
  stop(
    "Missing inputs:\n",
    paste(missing_files, collapse = "\n")
  )
}

condition_colors <- c(
  CON = "grey35",
  IK1 = "#B2182B"
)

highlight_start <- 38403500
highlight_end <- 38405500

plot_signal_overlay <- function(
    cfg,
    region,
    y_label,
    colors,
    y_max = NULL,
    win_size = 10
) {
  files <- setNames(cfg$file, cfg$sample)

  dat <- ssvFetchBigwig(
    file_paths = files,
    qgr = region,
    return_data.table = TRUE,
    win_size = win_size
  )

  dat[, sample := factor(sample, levels = cfg$sample)]

  # Light smoothing for full-locus display: 5 x 10-bp bins = ~50 bp
  setorder(dat, sample, start)
  dat[, y_smooth := data.table::frollmean(
    y,
    n = 5,
    align = "center",
    fill = NA_real_
  ), by = sample]

  p <- ggplot(
    dat,
    aes(
      x = start,
      y = y_smooth,
      fill = sample,
      color = sample
    )
  ) +
    annotate(
      "rect",
      xmin = highlight_start,
      xmax = highlight_end,
      ymin = -Inf,
      ymax = Inf,
      fill = "#F4E6A2",
      alpha = 0.28
    ) +
    geom_area(
      alpha = 0.22,
      linewidth = 0,
      position = "identity"
    ) +
    geom_line(
      linewidth = 0.35
    ) +
    scale_fill_manual(
      values = colors,
      drop = FALSE
    ) +
    scale_color_manual(
      values = colors,
      drop = FALSE
    ) +
    scale_x_continuous(
      expand = expansion(mult = c(0, 0)),
      labels = scales::label_number(
        scale = 1e-6,
        accuracy = 0.01,
        suffix = " Mb"
      )
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.04))
    ) +
    labs(
      x = NULL,
      y = y_label
    ) +
    theme_classic(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 9),
      axis.text.y = element_text(size = 8),
      legend.position = "none",
      legend.title = element_blank(),
      legend.text = element_text(size = 8),
      plot.margin = margin(1, 4, 1, 2)
    )

  if (!is.null(y_max)) {
    p <- p + coord_cartesian(ylim = c(0, y_max))
  }

  p
}


plot_signal_separate <- function(
    cfg,
    region,
    y_label,
    colors,
    y_max = NULL,
    win_size = 10
) {
  files <- setNames(cfg$file, cfg$sample)

  dat <- ssvFetchBigwig(
    file_paths = files,
    qgr = region,
    return_data.table = TRUE,
    win_size = win_size
  )

  dat[, sample := factor(sample, levels = cfg$sample)]
  setorder(dat, sample, start)

  dat[, y_smooth := data.table::frollmean(
    y,
    n = 5,
    align = "center",
    fill = NA_real_
  ), by = sample]

  p <- ggplot(
    dat,
    aes(
      x = start,
      y = y_smooth,
      fill = sample,
      color = sample
    )
  ) +
    annotate(
      "rect",
      xmin = highlight_start,
      xmax = highlight_end,
      ymin = -Inf,
      ymax = Inf,
      fill = "#F4E6A2",
      alpha = 0.28
    ) +
    geom_area(
      alpha = 0.55,
      linewidth = 0,
      na.rm = TRUE
    ) +
    geom_line(
      linewidth = 0.30,
      na.rm = TRUE
    ) +
    facet_wrap(
      ~sample,
      ncol = 1,
      scales = "fixed"
    ) +
    scale_fill_manual(values = colors, drop = FALSE) +
    scale_color_manual(values = colors, drop = FALSE) +
    scale_x_continuous(
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.04))
    ) +
    labs(
      x = NULL,
      y = y_label
    ) +
    theme_classic(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 9),
      axis.text.y = element_text(size = 8),
      strip.text = element_text(size = 8, hjust = 0),
      strip.background = element_blank(),
      legend.position = "none",
      panel.spacing.y = grid::unit(0.05, "lines"),
      plot.margin = margin(1, 4, 1, 2)
    )

  if (!is.null(y_max)) {
    p <- p + coord_cartesian(ylim = c(0, y_max))
  }

  p
}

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

sc_files <- list.files(
  sc_atac_dir,
  pattern = "\\.bw$",
  full.names = TRUE
)

if (!length(sc_files)) {
  stop("No developmental scATAC bigWigs found in ", sc_atac_dir)
}

sc_cfg <- data.table(
  file = sc_files,
  sample = tools::file_path_sans_ext(basename(sc_files))
)

sc_cfg <- sc_cfg[sample %in% cell_type_order]

sc_cfg <- sc_cfg[
  match(cell_type_order, sample)
]

if (!identical(sc_cfg$sample, cell_type_order)) {
  stop(
    "Expected developmental scATAC tracks: ",
    paste(cell_type_order, collapse = ", ")
  )
}

sc_colors_dt <- fread(sc_color_file)
sc_colors_dt[, cell_type := gsub(" ", "_", cell_type)]

development_colors <- setNames(
  sc_colors_dt$Hex,
  sc_colors_dt$cell_type
)[cell_type_order]

if (anyNA(development_colors)) {
  stop("Missing developmental scATAC colors")
}

sc_dat <- ssvFetchBigwig(
  file_paths = setNames(sc_cfg$file, sc_cfg$sample),
  qgr = main_gr,
  return_data.table = TRUE,
  win_size = 10
)

sc_dat[, sample := factor(
  sample,
  levels = cell_type_order
)]


# Export the binned signal values underlying Figure 4G.
source_data_dir <- "output/figure4_chromatin/source_data"
dir.create(source_data_dir, recursive = TRUE, showWarnings = FALSE)

fetch_source_signal <- function(cfg, assay) {
  dat <- ssvFetchBigwig(
    file_paths = setNames(cfg$file, cfg$sample),
    qgr = main_gr,
    return_data.table = TRUE,
    win_size = 10
  )

  dat[, sample := factor(sample, levels = cfg$sample)]
  setorder(dat, sample, start)

  dat[, plotted_signal := data.table::frollmean(
    y,
    n = 5,
    align = "center",
    fill = NA_real_
  ), by = sample]

  dat[, assay := assay]

  dat[, .(
    assay,
    sample = as.character(sample),
    seqnames = as.character(seqnames),
    start,
    end,
    signal = y,
    plotted_signal
  )]
}

source_main <- rbindlist(list(
  fetch_source_signal(cfg_ikaros, "IKAROS ChIP-seq"),
  fetch_source_signal(cfg_erg, "ERG ChIP-seq"),
  fetch_source_signal(cfg_atac, "ATAC-seq"),
  fetch_source_signal(cfg_rna, "RNA-seq minus strand")
))

source_sc <- copy(sc_dat)
source_sc[, assay := "Developmental scATAC-seq"]
source_sc[, plotted_signal := y]

source_sc <- source_sc[, .(
  assay,
  sample = as.character(sample),
  seqnames = as.character(seqnames),
  start,
  end,
  signal = y,
  plotted_signal
)]

source_4g <- rbindlist(
  list(source_main, source_sc),
  use.names = TRUE
)

fwrite(
  source_4g,
  file.path(
    source_data_dir,
    "Figure4G_locus_tracks_source_data.tsv.gz"
  ),
  sep = "\t"
)

p_sc_atac <- ggplot(
  sc_dat,
  aes(
    x = start,
    y = y,
    fill = sample,
    color = sample
  )
) +
  annotate(
    "rect",
    xmin = highlight_start,
    xmax = highlight_end,
    ymin = -Inf,
    ymax = Inf,
    fill = "#F4E6A2",
    alpha = 0.28
  ) +
  geom_area(
    alpha = 0.25,
    linewidth = 0
  ) +
  geom_line(
    linewidth = 0.35
  ) +
  facet_wrap(
    ~sample,
    ncol = 1,
    strip.position = "right",
    scales = "fixed",
    labeller = as_labeller(cell_type_labels)
  ) +
  scale_fill_manual(
    values = development_colors,
    drop = FALSE
  ) +
  scale_color_manual(
    values = development_colors,
    drop = FALSE
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0)),
    labels = scales::label_number(
      scale = 1e-6,
      accuracy = 0.01,
      suffix = " Mb"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.04))
  ) +
  labs(
    x = NULL,
    y = "Developmental\nscATAC-seq"
  ) +
  theme_classic(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 9),
    axis.text.y = element_text(size = 8),
    strip.text = element_text(size = 8),
    strip.background = element_blank(),
    legend.position = "none",
    plot.margin = margin(1, 4, 1, 2)
  )

gtf <- rtracklayer::import(gtf_file)

exons <- gtf[
  gtf$type == "exon" &
    as.character(seqnames(gtf)) == "chr21" &
    start(gtf) <= end(main_gr) &
    end(gtf) >= start(main_gr)
]

p_gene <- track_gene_reference(
  ref = exons,
  query_gr = main_gr,
  show_tss = TRUE,
  minus_strand_color = "black",
  plus_strand_color = "black",
  tss_arrow_size = 0.2,
  intron_thickness = 2,
  tss_over = 0.07
) +
  scale_x_continuous(
    labels = scales::label_number(
      scale = 1e-6,
      accuracy = 0.01,
      suffix = " Mb"
    )
  ) +
  labs(
    x = "chr21 position",
    y = "Genes"
  ) +
  theme_classic(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    legend.position = "none",
    plot.margin = margin(1, 4, 2, 2)
  )

p_ikaros <- plot_signal_separate(
  cfg_ikaros,
  main_gr,
  "IKAROS\nChIP-seq",
  condition_colors
)

p_erg <- plot_signal_separate(
  cfg_erg,
  main_gr,
  "ERG\nChIP-seq",
  condition_colors
)

p_atac <- plot_signal_separate(
  cfg_atac,
  main_gr,
  "ATAC-seq",
  condition_colors
)

p_rna <- plot_signal_overlay(
  cfg_rna,
  main_gr,
  "RNA-seq\n− strand",
  condition_colors,
  y_max = 200
)


# Compact view of the highlighted intronic ERG interval.
zoom_gr <- GRanges(
  "chr21",
  IRanges(38402000, 38407000)
)

plot_zoom_overlay <- function(
    cfg,
    y_label,
    colors,
    smoothing_bins = 5
) {
  dat <- ssvFetchBigwig(
    file_paths = setNames(cfg$file, cfg$sample),
    qgr = zoom_gr,
    return_data.table = TRUE,
    win_size = 10
  )

  dat[, sample := factor(sample, levels = cfg$sample)]
  setorder(dat, sample, start)

  dat[, y_smooth := data.table::frollmean(
    y,
    n = smoothing_bins,
    align = "center",
    fill = NA_real_
  ), by = sample]

  ggplot(
    dat,
    aes(
      x = start,
      y = y_smooth,
      color = sample,
      fill = sample
    )
  ) +
    annotate(
      "rect",
      xmin = highlight_start,
      xmax = highlight_end,
      ymin = -Inf,
      ymax = Inf,
      fill = "#F4E6A2",
      alpha = 0.28
    ) +
    geom_area(
      position = "identity",
      alpha = 0.16,
      linewidth = 0,
      na.rm = TRUE
    ) +
    geom_line(
      linewidth = 0.45,
      na.rm = TRUE
    ) +
    scale_color_manual(
      values = colors,
      drop = FALSE
    ) +
    scale_fill_manual(
      values = colors,
      drop = FALSE
    ) +
    scale_x_continuous(
      expand = expansion(mult = c(0, 0)),
      labels = scales::label_number(
        scale = 1e-6,
        accuracy = 0.001,
        suffix = " Mb"
      )
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.04))
    ) +
    labs(
      x = NULL,
      y = y_label,
      color = NULL,
      fill = NULL
    ) +
    theme_classic(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 9),
      axis.text.y = element_text(size = 8),
      legend.position = "none",
      plot.margin = margin(1, 4, 1, 2)
    )
}

p_zoom_ikaros <- plot_zoom_overlay(
  cfg_ikaros,
  "IKAROS\nChIP-seq",
  condition_colors
)

p_zoom_erg <- plot_zoom_overlay(
  cfg_erg,
  "ERG\nChIP-seq",
  condition_colors
)

p_zoom_atac <- plot_zoom_overlay(
  cfg_atac,
  "ATAC-seq",
  condition_colors
)

zoom_sc_dat <- ssvFetchBigwig(
  file_paths = setNames(sc_cfg$file, sc_cfg$sample),
  qgr = zoom_gr,
  return_data.table = TRUE,
  win_size = 10
)

zoom_sc_dat[, sample := factor(
  sample,
  levels = cell_type_order
)]

setorder(zoom_sc_dat, sample, start)

zoom_sc_dat[, y_smooth := data.table::frollmean(
  y,
  n = 5,
  align = "center",
  fill = NA_real_
), by = sample]

p_zoom_sc <- ggplot(
  zoom_sc_dat,
  aes(
    x = start,
    y = y_smooth,
    color = sample,
    fill = sample
  )
) +
  annotate(
    "rect",
    xmin = highlight_start,
    xmax = highlight_end,
    ymin = -Inf,
    ymax = Inf,
    fill = "#F4E6A2",
    alpha = 0.28
  ) +
  geom_area(
    alpha = 0.18,
    linewidth = 0,
    na.rm = TRUE
  ) +
  geom_line(
    linewidth = 0.40,
    na.rm = TRUE
  ) +
  facet_wrap(
    ~sample,
    ncol = 1,
    strip.position = "right",
    scales = "fixed",
    labeller = as_labeller(cell_type_labels)
  ) +
  scale_color_manual(
    values = development_colors,
    drop = FALSE
  ) +
  scale_fill_manual(
    values = development_colors,
    drop = FALSE
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0)),
    labels = scales::label_number(
      scale = 1e-6,
      accuracy = 0.001,
      suffix = " Mb"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = "chr21 position — ERG intronic site",
    y = "Developmental\nscATAC-seq"
  ) +
  theme_classic(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 7),
    axis.title.x = element_text(size = 9),
    axis.title.y = element_text(size = 9),
    strip.text = element_text(size = 7.5),
    strip.background = element_blank(),
    legend.position = "none",
    panel.spacing.y = grid::unit(0.04, "lines"),
    plot.margin = margin(1, 4, 2, 2)
  )

p_zoom <- wrap_plots(
  p_zoom_ikaros,
  p_zoom_erg,
  p_zoom_atac,
  p_zoom_sc,
  ncol = 1,
  heights = c(1, 1, 1, 3.6)
)

ggsave(
  file.path(
    output_dir,
    "Figure4G_ERG_locus_zoom.pdf"
  ),
  p_zoom,
  width = 4.6,
  height = 7.2,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    output_dir,
    "Figure4G_ERG_locus_zoom.png"
  ),
  p_zoom,
  width = 4.6,
  height = 7.2,
  units = "in",
  dpi = 300,
  bg = "white"
)

p_combined <- wrap_plots(
  p_ikaros,
  p_erg,
  p_atac,
  p_rna,
  p_sc_atac,
  p_gene,
  ncol = 1,
  heights = c(
    0.95,
    0.95,
    0.95,
    0.95,
    3.2,
    0.9
  )
)

ggsave(
  file.path(
    output_dir,
    "Figure4G_ERG_locus_tracks.pdf"
  ),
  p_combined,
  width = 11,
  height = 9,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    output_dir,
    "Figure4G_ERG_locus_tracks.png"
  ),
  p_combined,
  width = 11,
  height = 9,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat(
  "Wrote Figure 4G ERG locus tracks.\n"
)
