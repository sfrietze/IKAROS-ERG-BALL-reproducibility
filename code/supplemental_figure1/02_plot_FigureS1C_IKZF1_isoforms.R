#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(patchwork)
  library(seqsetvis)
  library(ssvTracks)
  library(ggbio)
})

figure_dir <- "output/supplemental_figure1/figures"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

junction_file <- paste0(
  "output/supplemental_figure1/source_data/",
  "IKZF1_selected_junctions.tsv"
)

region <- GRanges(
  "chr7",
  IRanges(50300000, 50410000)
)


cfg_rna <- data.table(
  file = c(
    "data/figure3/rna_bigwig/MXP5_GFP_merged.rpkm.reverse.bw",
    "data/figure3/rna_bigwig/MXP5_IK_merged.rpkm.reverse.bw",
    "data/supplemental_figure1/rna_bigwig/PDX2_CON.RNA.reverse.rpkm.bw",
    "data/supplemental_figure1/rna_bigwig/PDX2_IK1.RNA.reverse.rpkm.bw"
  ),
  cell_line = c(
    "MXP5", "MXP5",
    "PDX2", "PDX2"
  ),
  condition = c(
    "CON", "IK1",
    "CON", "IK1"
  )
)

missing <- cfg_rna[!file.exists(file), file]

if (length(missing)) {
  stop(
    "Missing RNA bigWigs:\n",
    paste(missing, collapse = "\n")
  )
}

rna_list <- lapply(seq_len(nrow(cfg_rna)), function(i) {

  z <- ssvFetchBigwig(
    file_paths = setNames(
      cfg_rna$file[i],
      paste(
        cfg_rna$cell_line[i],
        cfg_rna$condition[i],
        sep = "_"
      )
    ),
    qgr = region,
    return_data.table = TRUE,
    win_size = 10
  )

  z[, cell_line := cfg_rna$cell_line[i]]
  z[, condition := cfg_rna$condition[i]]

  z
})

rna <- rbindlist(rna_list)

rna[, cell_line := factor(
  cell_line,
  levels = c("MXP5", "PDX2")
)]

rna[, condition := factor(
  condition,
  levels = c("CON", "IK1")
)]

p_rna <- ggplot(
  rna,
  aes(
    x = start,
    y = y
  )
) +
  ggplot2::geom_area(
    fill = "#737373",
    alpha = 0.35,
    linewidth = 0
  ) +
  ggplot2::geom_line(
    color = "#303030",
    linewidth = 0.35
  ) +
  facet_grid(
    cell_line ~ condition,
    scales = "free_y"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = NULL,
    y = "RNA-seq\nRPKM"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 9
    ),
    panel.spacing.y = grid::unit(0.35, "lines"),
    plot.margin = margin(2, 5, 1, 2)
  )


j <- fread(junction_file)

j <- j[
  ,
  .(
    mean_reads = mean(total_reads)
  ),
  by = .(
    cell_line,
    condition,
    junction,
    start,
    end
  )
]

j[, cell_line := factor(
  cell_line,
  levels = c("MXP5", "PDX2")
)]

j[, condition := factor(
  condition,
  levels = c("CON", "IK1")
)]

j[, junction_class := fifelse(
  grepl("_skip_", junction),
  "Exon-skipping",
  "Canonical"
)]

j[, arc_height := sqrt(mean_reads)]

j[
  ,
  arc_height := arc_height / max(arc_height),
  by = .(cell_line, condition)
]

j[, read_label := fifelse(
  mean_reads >= 3,
  sprintf("%.0f", mean_reads),
  ""
)]

arc_gr <- GRanges(
  seqnames = rep("chr7", nrow(j)),
  ranges = IRanges(
    start = j$start,
    end = j$end
  ),
  cell_line = j$cell_line,
  condition = j$condition,
  arc_height = j$arc_height,
  junction_class = j$junction_class
)

junction_colors <- c(
  "Canonical" = "black",
  "Exon-skipping" = "#2166AC"
)

p_arc <- ggplot() +
  geom_arch(
    arc_gr,
    aes(
      height = arc_height,
      color = junction_class
    ),
    linewidth = 0.6
  ) +
  facet_grid(
    cell_line ~ condition
  ) +
  scale_color_manual(
    values = junction_colors,
    name = NULL
  ) +
  coord_cartesian(
    xlim = c(start(region), end(region)),
    ylim = c(0, 1.18),
    clip = "off"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = "Splice\njunctions"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 9
    ),
    legend.position = "top",
    legend.key.width = grid::unit(1.0, "lines"),
    panel.spacing.y = grid::unit(0.35, "lines"),
    plot.margin = margin(1, 5, 1, 2)
  )

arc_labels <- j[
  read_label != "",
  .(
    cell_line,
    condition,
    junction_class,
    x = (start + end) / 2,
    y = arc_height + 0.045,
    label = read_label
  )
]

p_arc <- p_arc +
  ggplot2::geom_text(
    data = arc_labels,
    aes(
      x = x,
      y = y,
      label = label,
      color = junction_class
    ),
    inherit.aes = FALSE,
    size = 2.35,
    vjust = 0,
    show.legend = FALSE
  )


exons <- data.table(
  exon = paste0("E", 1:8),
  xmin = c(
    50304820,
    50319047,
    50327637,
    50376532,
    50382539,
    50387344,
    50391728,
    50399917
  ),
  xmax = c(
    50304923,
    50319102,
    50327758,
    50376794,
    50382708,
    50387471,
    50391864,
    50400050
  )
)

exons[, xmid := (xmin + xmax) / 2]

p_gene <- ggplot(exons) +
  ggplot2::geom_segment(
    aes(
      x = min(exons$xmin),
      xend = max(exons$xmax),
      y = 0.5,
      yend = 0.5
    ),
    linewidth = 0.65,
    color = "black"
  ) +
  ggplot2::geom_rect(
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = 0.34,
      ymax = 0.66
    ),
    fill = "black",
    color = "black"
  ) +
  ggplot2::geom_text(
    aes(
      x = xmid,
      y = 0.16,
      label = exon
    ),
    size = 2.8,
    vjust = 1
  ) +
  coord_cartesian(
    xlim = c(start(region), end(region)),
    ylim = c(0.02, 0.78),
    clip = "off"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0)),
    labels = scales::label_number(
      scale = 1e-6,
      accuracy = 0.01,
      suffix = " Mb"
    )
  ) +
  labs(
    x = "chr7 position",
    y = expression(italic(IKZF1))
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    plot.margin = margin(1, 5, 4, 2)
  )

combined <- wrap_plots(
  p_rna,
  p_arc,
  p_gene,
  ncol = 1,
  heights = c(2.0, 2.2, 0.65)
)

ggplot2::ggsave(
  file.path(
    figure_dir,
    "FigureS1C_IKZF1_isoforms.pdf"
  ),
  combined,
  width = 8.2,
  height = 8.2,
  units = "in",
  device = cairo_pdf
)

ggplot2::ggsave(
  file.path(
    figure_dir,
    "FigureS1C_IKZF1_isoforms.png"
  ),
  combined,
  width = 8.2,
  height = 8.2,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat(
  "\nCreated:\n",
  file.path(
    figure_dir,
    "FigureS1C_IKZF1_isoforms.pdf"
  ),
  "\n"
)
