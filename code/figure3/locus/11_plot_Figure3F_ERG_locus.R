#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(patchwork)
  library(seqsetvis)
  library(ssvTracks)
})

output_dir <- "output/figure3/locus"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

main_gr <- GRanges(
  "chr21",
  IRanges(38371790, 38525000)
)

cfg_ikaros <- data.table(
  file = c(
    "data/figure3/bigwig/MXP5_GFP_Ikaros.round2_merged.rpkm.bw",
    "data/figure3/bigwig/MXP5_IK1_Ikaros_merged.rpkm.bw"
  ),
  sample = c("CON", "IK1")
)

cfg_erg <- data.table(
  file = c(
    "data/figure3/bigwig/MXP5_GFP_ERG_merged.rpkm.bw",
    "data/figure3/bigwig/MXP5_IK1_ERG_merged.rpkm.bw"
  ),
  sample = c("CON", "IK1")
)

cfg_atac <- data.table(
  file = c(
    "data/figure3/bigwig/MXP5_GFP_ATAC_merged.rpkm.bw",
    "data/figure3/bigwig/MXP5_IK1_ATAC_merged.rpkm.bw"
  ),
  sample = c("CON", "IK1")
)

cfg_rna <- data.table(
  file = c(
    "data/figure3/rna_bigwig/MXP5_GFP_merged.rpkm.reverse.bw",
    "data/figure3/rna_bigwig/MXP5_IK_merged.rpkm.reverse.bw"
  ),
  sample = c("CON", "IK1")
)

gtf_file <- "data/figure3/annotation/gencode.v36.annotation.gtf"

sc_atac_dir <- "data/figure3/developmental_scATAC"

sc_color_file <- "data/figure3/developmental_scATAC/sc_cell_type_colors.txt"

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

ikaros_colors <- c(
  CON = "#A6CEE3",
  IK1 = "#1F78B4"
)

erg_colors <- c(
  CON = "#F4A6B8",
  IK1 = "#E67E22"
)

atac_colors <- c(
  CON = "#CAB2D6",
  IK1 = "#6A3D9A"
)

rna_colors <- c(
  CON = "#BDBDBD",
  IK1 = "#252525"
)

plot_signal_faceted <- function(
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

  p <- ggplot(
    dat,
    aes(
      x = start,
      y = y,
      fill = sample,
      color = sample
    )
  ) +
    geom_area(
      alpha = 0.30,
      linewidth = 0
    ) +
    geom_line(
      linewidth = 0.35
    ) +
    facet_wrap(
      ~sample,
      ncol = 1,
      strip.position = "right",
      scales = "fixed"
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
      strip.text = element_text(size = 8),
      strip.background = element_blank(),
      legend.position = "none",
      plot.margin = margin(1, 4, 1, 2)
    )

  if (!is.null(y_max)) {
    p <- p + coord_cartesian(ylim = c(0, y_max))
  }

  p
}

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

  p <- ggplot(
    dat,
    aes(
      x = start,
      y = y,
      fill = sample,
      color = sample
    )
  ) +
    geom_area(
      alpha = 0.30,
      linewidth = 0,
      position = "identity"
    ) +
    geom_line(
      linewidth = 0.4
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
      legend.position = "right",
      legend.title = element_blank(),
      legend.text = element_text(size = 8),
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

p_sc_atac <- ggplot(
  sc_dat,
  aes(
    x = start,
    y = y,
    fill = sample,
    color = sample
  )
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

p_ikaros <- plot_signal_faceted(
  cfg_ikaros,
  main_gr,
  "IKAROS\nChIP-seq",
  ikaros_colors
)

p_erg <- plot_signal_faceted(
  cfg_erg,
  main_gr,
  "ERG\nChIP-seq",
  erg_colors
)

p_atac <- plot_signal_faceted(
  cfg_atac,
  main_gr,
  "ATAC-seq",
  atac_colors
)

p_rna <- plot_signal_overlay(
  cfg_rna,
  main_gr,
  "RNA-seq\n− strand",
  rna_colors,
  y_max = 100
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
    1.5,
    1.5,
    1.5,
    1.0,
    3.3,
    0.9
  )
)

ggsave(
  file.path(
    output_dir,
    "Figure3F_ERG_locus_tracks.pdf"
  ),
  p_combined,
  width = 11,
  height = 13,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    output_dir,
    "Figure3F_ERG_locus_tracks.png"
  ),
  p_combined,
  width = 11,
  height = 13,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat(
  "Wrote Figure 3F ERG locus tracks.\n"
)

zoom_gr <- GRanges(
  "chr21",
  IRanges(38403500, 38405500)
)

z_ikaros <- plot_signal_faceted(
  cfg_ikaros,
  zoom_gr,
  "IKAROS\nChIP-seq",
  ikaros_colors
)

z_erg <- plot_signal_faceted(
  cfg_erg,
  zoom_gr,
  "ERG\nChIP-seq",
  erg_colors
)

z_atac <- plot_signal_faceted(
  cfg_atac,
  zoom_gr,
  "ATAC-seq",
  atac_colors
)

z_rna <- plot_signal_overlay(
  cfg_rna,
  zoom_gr,
  "RNA-seq\n− strand",
  rna_colors,
  y_max = 100
)

z_sc_dat <- ssvFetchBigwig(
  file_paths = setNames(sc_cfg$file, sc_cfg$sample),
  qgr = zoom_gr,
  return_data.table = TRUE,
  win_size = 5
)

z_sc_dat[, sample := factor(
  sample,
  levels = cell_type_order
)]

z_sc_atac <- ggplot(
  z_sc_dat,
  aes(
    x = start,
    y = y,
    fill = sample,
    color = sample
  )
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
      big.mark = ",",
      accuracy = 1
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

zoom_exons <- gtf[
  gtf$type == "exon" &
    !is.na(gtf$gene_name) &
    gtf$gene_name == "ERG" &
    as.character(seqnames(gtf)) == "chr21" &
    start(gtf) <= end(zoom_gr) &
    end(gtf) >= start(zoom_gr)
]

z_gene <- track_gene_reference(
  ref = zoom_exons,
  query_gr = zoom_gr,
  show_tss = TRUE,
  minus_strand_color = "black",
  plus_strand_color = "black",
  tss_arrow_size = 0.2,
  intron_thickness = 2,
  tss_over = 0.07
) +
  scale_x_continuous(
    labels = scales::label_number(
      big.mark = ",",
      accuracy = 1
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

p_zoom <- wrap_plots(
  z_ikaros,
  z_erg,
  z_atac,
  z_rna,
  z_sc_atac,
  z_gene,
  ncol = 1,
  heights = c(
    1.5,
    1.5,
    1.5,
    1.0,
    3.3,
    0.9
  )
)

ggsave(
  file.path(
    output_dir,
    "Figure3F_ERG_locus_zoom.pdf"
  ),
  p_zoom,
  width = 4.0,
  height = 13,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    output_dir,
    "Figure3F_ERG_locus_zoom.png"
  ),
  p_zoom,
  width = 4.0,
  height = 13,
  units = "in",
  dpi = 300,
  bg = "white"
)
