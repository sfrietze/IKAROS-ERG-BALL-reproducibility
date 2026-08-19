#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(patchwork)
  library(seqsetvis)
})

ikaros_file <- "data/supplemental_figure3/derived/sqc_IKAROS.rds"
erg_file <- "data/supplemental_figure3/derived/sqc_ERG.rds"

outdir <- "output/supplemental_figure3"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

files <- c(
  IKAROS = ikaros_file,
  ERG = erg_file
)

missing_files <- files[!file.exists(files)]

if (length(missing_files)) {
  stop(
    "Missing ssvQC files:\n",
    paste(missing_files, collapse = "\n")
  )
}

sqc_ikaros <- readRDS(ikaros_file)
sqc_erg <- readRDS(erg_file)

clean_sample_name <- function(x, assay) {
  x <- gsub("\n", "_", x)
  x <- gsub("\\\\n", "_", x)
  x <- gsub("_+", "_", x)

  is_input <- grepl(
    "input",
    x,
    ignore.case = TRUE
  )

  x <- gsub("^MXP5_", "", x)
  x <- gsub("_round[0-9A-Za-z]+$", "", x)
  x <- gsub("GFP", "CON", x)
  x <- gsub("_IK_", "_IK1_", x)

  if (assay == "ERG") {
    needs_prefix <- !grepl("^ERG_", x)
    x[needs_prefix] <- paste0(
      "ERG_",
      x[needs_prefix]
    )
  }

  if (assay == "IKAROS") {
    x <- gsub("^Ikaros_", "IKAROS_", x)

    needs_prefix <- !grepl("^IKAROS_", x)
    x[needs_prefix] <- paste0(
      "IKAROS_",
      x[needs_prefix]
    )
  }

  x[is_input] <- paste0(
    assay,
    "_Input"
  )

  x
}

extract_qc <- function(sqc, assay) {
  frip_dt <- as.data.table(
    sqc$FRIP$All_features$All_signal
  )

  qc <- frip_dt[
    ,
    .(
      mean_frip = mean(
        frip,
        na.rm = TRUE
      ),
      mapped_reads = unique(
        mapped_reads
      )[1]
    ),
    by = name
  ]

  qc[
    ,
    sample := clean_sample_name(
      as.character(name),
      assay
    )
  ]

  qc[
    ,
    assay := assay
  ]

  qc[
    ,
    condition := fifelse(
      grepl(
        "input",
        sample,
        ignore.case = TRUE
      ),
      "Input",
      fifelse(
        grepl(
          "_IK1",
          sample
        ),
        "IK1",
        "Control"
      )
    )
  ]

  qc[]
}

qc_erg <- extract_qc(
  sqc_erg,
  "ERG"
)

qc_ikaros <- extract_qc(
  sqc_ikaros,
  "IKAROS"
)

qc_dt <- rbindlist(
  list(
    qc_erg,
    qc_ikaros
  ),
  use.names = TRUE,
  fill = TRUE
)

sample_order <- c(
  "ERG_CON_rep1",
  "ERG_CON_rep2",
  "ERG_IK1_rep1",
  "ERG_IK1_rep2",
  "ERG_Input",
  "IKAROS_CON_rep1",
  "IKAROS_CON_rep2",
  "IKAROS_IK1_rep1",
  "IKAROS_IK1_rep2",
  "IKAROS_Input"
)

qc_dt[
  ,
  sample := factor(
    sample,
    levels = sample_order
  )
]

if (anyNA(qc_dt$sample)) {
  stop(
    "Unexpected QC sample names:\n",
    paste(
      unique(
        qc_dt[
          is.na(sample),
          as.character(name)
        ]
      ),
      collapse = "\n"
    )
  )
}

condition_colors <- c(
  "ERG Control" = "#F4A582",
  "ERG IK1" = "#B2182B",
  "IKAROS Control" = "#A6CEE3",
  "IKAROS IK1" = "#333399",
  "Input" = "#999999"
)

qc_dt[
  ,
  fill_group := fifelse(
    condition == "Input",
    "Input",
    paste(
      assay,
      condition
    )
  )
]

qc_dt[
  ,
  assay := factor(
    assay,
    levels = c(
      "ERG",
      "IKAROS"
    )
  )
]

p_reads <- ggplot(
  qc_dt,
  aes(
    x = sample,
    y = mapped_reads / 1e6,
    fill = fill_group
  )
) +
  geom_col(
    width = 0.92
  ) +
  facet_grid(
    . ~ assay,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_manual(
    values = condition_colors,
    breaks = c(
      "ERG Control",
      "ERG IK1",
      "IKAROS Control",
      "IKAROS IK1",
      "Input"
    ),
    labels = c(
      "ERG Control",
      "ERG IK1",
      "IKAROS Control",
      "IKAROS IK1",
      "Input"
    )
  ) +
  labs(
    x = NULL,
    y = "Mapped Reads (million)"
  ) +
  theme_classic(
    base_size = 10
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 8,
      color = "black"
    ),
    axis.line = element_line(
      color = "black"
    ),
    axis.ticks = element_line(
      color = "black"
    ),
    strip.background = element_blank(),
    strip.text = element_blank(),
    panel.spacing.x = unit(
      0.04,
      "in"
    ),
    legend.position = "none"
  )

frip_plot_dt <- qc_dt[
  condition != "Input"
]

p_frip <- ggplot(
  frip_plot_dt,
  aes(
    x = sample,
    y = mean_frip,
    fill = fill_group
  )
) +
  geom_col(
    width = 0.92
  ) +
  facet_grid(
    . ~ assay,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_manual(
    values = condition_colors,
    breaks = c(
      "ERG Control",
      "ERG IK1",
      "IKAROS Control",
      "IKAROS IK1"
    ),
    labels = c(
      "ERG Control",
      "ERG IK1",
      "IKAROS Control",
      "IKAROS IK1"
    )
  ) +
  labs(
    x = NULL,
    y = "FRiP (%)"
  ) +
  theme_classic(
    base_size = 10
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 8,
      color = "black"
    ),
    axis.line = element_line(
      color = "black"
    ),
    axis.ticks = element_line(
      color = "black"
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      size = 9
    ),
    panel.spacing.x = unit(
      0.04,
      "in"
    ),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.key.size = unit(
      0.45,
      "cm"
    ),
    legend.text = element_text(
      size = 8
    )
  )

panel_a <- wrap_plots(
  p_reads,
  p_frip,
  ncol = 1,
  heights = c(
    1,
    1
  ),
  guides = "collect"
)

clean_peak_list <- function(sqc, assay) {
  peak_list <- sqc$features_config$loaded_features$All_features

  new_names <- clean_sample_name(
    names(peak_list),
    assay
  )

  names(peak_list) <- new_names

  peak_list
}

erg_peaks <- clean_peak_list(
  sqc_erg,
  "ERG"
)

ikaros_peaks <- clean_peak_list(
  sqc_ikaros,
  "IKAROS"
)

select_replicates <- function(
    peak_list,
    assay,
    condition
) {
  pattern <- paste0(
    "^",
    assay,
    "_",
    condition,
    "_rep[12]$"
  )

  x <- peak_list[
    grepl(
      pattern,
      names(peak_list)
    )
  ]

  x <- x[
    order(
      names(x)
    )
  ]

  if (length(x) != 2L) {
    stop(
      "Expected two peak sets matching ",
      pattern,
      "; found: ",
      paste(
        names(x),
        collapse = ", "
      )
    )
  }

  x
}

erg_con_peaks <- select_replicates(
  erg_peaks,
  "ERG",
  "CON"
)

erg_ik1_peaks <- select_replicates(
  erg_peaks,
  "ERG",
  "IK1"
)

ikaros_con_peaks <- select_replicates(
  ikaros_peaks,
  "IKAROS",
  "CON"
)

ikaros_ik1_peaks <- select_replicates(
  ikaros_peaks,
  "IKAROS",
  "IK1"
)

make_euler <- function(
    peak_list,
    colors
) {
  overlaps <- ssvOverlapIntervalSets(
    peak_list
  )

  ssvFeatureEuler(
    overlaps,
    shape = "ellipse",
    fill_alpha = 0.75,
    line_alpha = 0.9,
    circle_colors = setNames(
      colors,
      names(peak_list)
    )
  )
}

p_erg_con <- make_euler(
  erg_con_peaks,
  c(
    "#F4A582",
    "#F4A582"
  )
)

p_erg_ik1 <- make_euler(
  erg_ik1_peaks,
  c(
    "#B2182B",
    "#B2182B"
  )
)

p_ikaros_con <- make_euler(
  ikaros_con_peaks,
  c(
    "#A6CEE3",
    "#A6CEE3"
  )
)

p_ikaros_ik1 <- make_euler(
  ikaros_ik1_peaks,
  c(
    "#7373B5",
    "#7373B5"
  )
)

panel_b <- (
  p_erg_con | p_ikaros_con
) / (
  p_erg_ik1 | p_ikaros_ik1
) +
  plot_annotation(
    title = NULL
  )

ggsave(
  file.path(
    outdir,
    "FigureS3A_ChIPseq_QC.pdf"
  ),
  panel_a,
  width = 7.2,
  height = 6.0,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "FigureS3A_ChIPseq_QC.png"
  ),
  panel_a,
  width = 7.2,
  height = 6.0,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(
    outdir,
    "FigureS3B_replicate_peak_overlap.pdf"
  ),
  panel_b,
  width = 8.5,
  height = 6.0,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "FigureS3B_replicate_peak_overlap.png"
  ),
  panel_b,
  width = 8.5,
  height = 6.0,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat(
  "QC samples:\n"
)

print(
  qc_dt[
    ,
    .(
      assay,
      sample,
      mapped_reads,
      mean_frip
    )
  ]
)

cat(
  "\nPeak counts:\n"
)

print(
  data.table(
    sample = c(
      names(erg_con_peaks),
      names(erg_ik1_peaks),
      names(ikaros_con_peaks),
      names(ikaros_ik1_peaks)
    ),
    peaks = c(
      vapply(
        erg_con_peaks,
        length,
        integer(1)
      ),
      vapply(
        erg_ik1_peaks,
        length,
        integer(1)
      ),
      vapply(
        ikaros_con_peaks,
        length,
        integer(1)
      ),
      vapply(
        ikaros_ik1_peaks,
        length,
        integer(1)
      )
    )
  )
)
