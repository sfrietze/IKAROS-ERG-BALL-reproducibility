suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(seqsetvis)
  library(ssvTracks)
  library(ggplot2)
})

bigwig_dir <- Sys.getenv("FIG2_SCATAC_BW_DIR")

if (!nzchar(bigwig_dir)) {
  stop(
    "Set FIG2_SCATAC_BW_DIR to the directory containing ",
    "the six lineage pseudobulk ATAC-seq BigWigs."
  )
}

gtf_file <- Sys.getenv("FIG2_GTF")

if (!nzchar(gtf_file)) {
  stop("Set FIG2_GTF to the GENCODE v36 annotation file.")
}

manifest_file <- "code/figure2/multiome/resources/Figure2H_scATAC_tracks.tsv"
color_file <- "code/figure2/multiome/resources/sc_cell_type_colors.txt"

figure_dir <- "output/figure2/figures"
source_dir <- "output/figure2/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

track_manifest <- fread(manifest_file)

required_columns <- c(
  "cell_type",
  "display_label",
  "filename"
)

missing_columns <- setdiff(
  required_columns,
  names(track_manifest)
)

if (length(missing_columns) > 0L) {
  stop(
    "Track manifest must contain: ",
    paste(required_columns, collapse = ", ")
  )
}

track_manifest[
  ,
  file := file.path(
    bigwig_dir,
    filename
  )
]

if (!all(file.exists(track_manifest$file))) {
  stop(
    "Missing pseudobulk BigWigs:\n",
    paste(
      track_manifest$file[
        !file.exists(track_manifest$file)
      ],
      collapse = "\n"
    )
  )
}

if (!file.exists(gtf_file)) {
  stop("GTF file not found: ", gtf_file)
}

cell_types <- as.character(
  track_manifest$cell_type
)

display_labels <- setNames(
  track_manifest$display_label,
  cell_types
)

track_manifest[
  ,
  cell_type := factor(
    cell_type,
    levels = cell_types
  )
]

track_cfg <- track_manifest[
  ,
  .(
    file,
    cell_type
  )
]

track_cfg[
  ,
  sample := cell_type
]

color_dt <- fread(color_file)

color_dt[
  ,
  cell_type := gsub(
    " ",
    "_",
    cell_type
  )
]

color_map <- setNames(
  color_dt$Hex,
  color_dt$cell_type
)

color_map <- color_map[
  cell_types
]

if (anyNA(color_map)) {
  stop(
    "Missing one or more lineage colors in: ",
    color_file
  )
}

query_gr <- GRanges(
  "chr21",
  IRanges(
    38391790,
    38848309
  ),
  strand = "-"
)

gtf <- import(gtf_file)

erg_exons <- gtf[
  gtf$type == "exon" &
    gtf$gene_name == "ERG" &
    as.character(seqnames(gtf)) == "chr21"
]

if ("level" %in% names(mcols(erg_exons))) {
  erg_exons <- erg_exons[
    is.na(erg_exons$level) |
      erg_exons$level %in% c(1, 2)
  ]
}

p_sc_atac <- track_chip(
  track_cfg,
  fetch_fun = seqsetvis::ssvFetchBigwig,
  color_VAR = "cell_type",
  fill_VAR = "cell_type",
  facet_VAR = "cell_type",
  color_mapping = color_map,
  fill_mapping = color_map,
  query_gr = query_gr
) +
  coord_cartesian(
    ylim = c(0, 5.3)
  ) +
  scale_y_continuous(
    breaks = c(0, 5.3),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    y = "scATAC",
    x = NULL
  ) +
  guides(
    color = "none",
    fill = "none"
  ) +
  theme_classic(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text.y = element_text(
      angle = 0,
      hjust = 0,
      size = 9
    ),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.spacing.y = grid::unit(0.04, "lines")
  )

p_gene <- track_gene_reference(
  erg_exons,
  query_gr = query_gr,
  show_tss = TRUE,
  minus_strand_color = "black",
  plus_strand_color = "black",
  tss_arrow_size = 0.2,
  intron_thickness = 3,
  tss_over = 0.07
) +
  labs(
    y = expression(italic("ERG")),
    x = NULL
  ) +
  guides(
    color = "none",
    fill = "none"
  ) +
  theme_classic(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  )

panel_h <- assemble_tracks(
  list(
    p_sc_atac,
    p_gene
  ),
  query_gr = query_gr,
  rel_heights = c(
    6,
    1.25
  )
)

source_data <- ssvFetchBigwig(
  setNames(
    track_manifest$file,
    cell_types
  ),
  qgr = query_gr,
  return_data.table = TRUE,
  win_size = 10
)

source_data[
  ,
  cell_type := display_labels[
    as.character(sample)
  ]
]

fwrite(
  source_data,
  file.path(
    source_dir,
    "Figure2H_ERG_scATAC_tracks_source_data.tsv.gz"
  ),
  sep = "\t"
)

ggsave(
  file.path(
    figure_dir,
    "Figure2H_ERG_scATAC_tracks.pdf"
  ),
  panel_h,
  width = 3.4,
  height = 4.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure2H_ERG_scATAC_tracks.png"
  ),
  panel_h,
  width = 3.4,
  height = 4.2,
  dpi = 400,
  bg = "white"
)

message(
  "Figure 2H written to: ",
  figure_dir
)
