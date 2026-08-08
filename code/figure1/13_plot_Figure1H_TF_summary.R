#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggnewscale)
})

grn_file <- "output/figure1/source_data/Figure1H_mean_target_degree.tsv"
rna_file <- "data/rna/deseq2_results.tsv.gz"
tobias_file <- "output/supplemental_tables/TableS5_TOBIAS_footprinting_results.tsv.gz"

figure_dir <- "output/figure1/figures"
source_dir <- "output/figure1/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  grn_file,
  rna_file,
  tobias_file
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0L) {
  stop(
    "Missing input files:\n",
    paste(missing_files, collapse = "\n")
  )
}

selected_tfs <- data.table(
  TF = c(
    "SPIB",
    "PAX5",
    "EBF1",
    "ETS1",
    "IKZF1",
    "SPI1",
    "RUNX2",
    "IRF1",
    "BACH2",
    "JUNB",
    "STAT5A",
    "KLF6",
    "ERG",
    "CEBPA",
    "ELK3",
    "ETV5",
    "NR3C1",
    "TCF4",
    "E2F3",
    "TFAP4",
    "ETV6",
    "TEAD4",
    "TCF7L2",
    "FOSL2",
    "MYB",
    "IRF4",
    "LEF1",
    "FLI1",
    "IRF8",
    "CTCF",
    "FOXO1",
    "RUNX1",
    "GABPA",
    "ELF1",
    "TBP",
    "MAX",
    "RUNX3"
  ),
  expression_category = c(
    rep("Activated", 12),
    rep("Repressed", 12),
    rep("Unchanged", 13)
  ),
  display_order = seq_len(37)
)

grn <- fread(grn_file)

required_grn_columns <- c(
  "TF",
  "CON_mean_target_degree",
  "IK1_mean_target_degree",
  "target_degree_change",
  "absolute_target_degree_change"
)

missing_grn_columns <- setdiff(
  required_grn_columns,
  names(grn)
)

if (length(missing_grn_columns) > 0L) {
  stop(
    "Missing GRN columns: ",
    paste(missing_grn_columns, collapse = ", ")
  )
}

grn <- grn[
  ,
  .(
    TF = as.character(TF),
    CON_target_degree =
      as.numeric(CON_mean_target_degree),
    IK1_target_degree =
      as.numeric(IK1_mean_target_degree),
    degree_change =
      as.numeric(target_degree_change),
    absolute_degree_difference =
      as.numeric(absolute_target_degree_change)
  )
]

rna <- fread(rna_file)

required_rna_columns <- c(
  "Gene",
  "log2FoldChange",
  "padj"
)

missing_rna_columns <- setdiff(
  required_rna_columns,
  names(rna)
)

if (length(missing_rna_columns) > 0L) {
  stop(
    "Missing RNA columns: ",
    paste(missing_rna_columns, collapse = ", ")
  )
}

rna[
  ,
  log2FoldChange := suppressWarnings(
    as.numeric(log2FoldChange)
  )
]

rna[
  ,
  padj := suppressWarnings(
    as.numeric(padj)
  )
]

rna <- rna[
  !is.na(Gene) &
    Gene != "",
  .(
    TF = as.character(Gene),
    log2FoldChange,
    padj
  )
]

rna <- rna[
  order(
    TF,
    is.na(padj),
    padj
  )
][
  !duplicated(TF)
]

rna[
  ,
  log10padj := fifelse(
    is.finite(padj),
    -log10(
      pmax(
        padj,
        1e-300
      )
    ),
    NA_real_
  )
]

tobias <- fread(tobias_file)

required_tobias_columns <- c(
  "TF",
  "motif_name",
  "footprint_score_change",
  "pvalue",
  "direction"
)

missing_tobias_columns <- setdiff(
  required_tobias_columns,
  names(tobias)
)

if (length(missing_tobias_columns) > 0L) {
  stop(
    "Missing TOBIAS columns: ",
    paste(missing_tobias_columns, collapse = ", ")
  )
}

tobias[
  TF == "IKAROS",
  TF := "IKZF1"
]

tobias[
  ,
  footprint_score_change := suppressWarnings(
    as.numeric(footprint_score_change)
  )
]

tobias[
  ,
  pvalue := suppressWarnings(
    as.numeric(pvalue)
  )
]

tobias <- tobias[
  !is.na(TF) &
    TF != "" &
    is.finite(footprint_score_change),
  .(
    TF = as.character(TF),
    motif_name,
    output_prefix,
    footprint_score_change,
    pvalue,
    direction
  )
]

tobias[
  ,
  motif_priority := fifelse(
    TF == "IKZF1" &
      grepl(
        "IKAROS_manual_1off",
        output_prefix,
        fixed = TRUE
      ),
    1L,
    2L
  )
]

tobias <- tobias[
  order(
    TF,
    motif_priority,
    is.na(pvalue),
    pvalue,
    -abs(footprint_score_change)
  )
][
  !duplicated(TF)
]

tobias[
  ,
  `:=`(
    footprint_delta =
      -footprint_score_change,
    absolute_footprint_delta =
      abs(footprint_score_change)
  )
]

plot_df <- merge(
  selected_tfs,
  grn,
  by = "TF",
  all.x = TRUE,
  sort = FALSE
)

plot_df <- merge(
  plot_df,
  rna,
  by = "TF",
  all.x = TRUE,
  sort = FALSE
)

plot_df <- merge(
  plot_df,
  tobias,
  by = "TF",
  all.x = TRUE,
  sort = FALSE
)

setorder(
  plot_df,
  display_order
)

plot_df[
  ,
  expression_category := factor(
    expression_category,
    levels = c(
      "Activated",
      "Repressed",
      "Unchanged"
    )
  )
]

plot_df[
  ,
  TF := factor(
    TF,
    levels = rev(
      selected_tfs$TF
    )
  )
]

missing_grn <- plot_df[
  is.na(degree_change),
  as.character(TF)
]

missing_rna <- plot_df[
  is.na(log2FoldChange),
  as.character(TF)
]

missing_tobias <- plot_df[
  is.na(footprint_delta),
  as.character(TF)
]

if (length(missing_grn) > 0L) {
  warning(
    "TFs missing GRN values: ",
    paste(missing_grn, collapse = ", ")
  )
}

if (length(missing_rna) > 0L) {
  warning(
    "TFs missing RNA-seq values: ",
    paste(missing_rna, collapse = ", ")
  )
}

if (length(missing_tobias) > 0L) {
  warning(
    "TFs missing TOBIAS values: ",
    paste(missing_tobias, collapse = ", ")
  )
}

grn_limit <- 750
rna_limit <- 5
footprint_limit <- 0.40

plot_df[
  ,
  grn_size_plot := pmin(
    absolute_degree_difference,
    1000
  )
]

p <- ggplot(
  plot_df,
  aes(
    y = TF
  )
) +
  geom_point(
    aes(
      x = "GRN\nconnectivity",
      size = grn_size_plot,
      fill = degree_change
    ),
    shape = 21,
    colour = "grey55",
    stroke = 0.6,
    na.rm = TRUE
  ) +
  scale_fill_gradient2(
    low = "#5E4FA2",
    mid = "#FFFFFF",
    high = "#F46D43",
    midpoint = 0,
    limits = c(
      -grn_limit,
      grn_limit
    ),
    breaks = c(
      -750,
      -250,
      0,
      250,
      750
    ),
    oob = scales::squish,
    name = expression(
      Delta~"target degree"
    )
  ) +
  scale_size_continuous(
    range = c(
      1.5,
      8.0
    ),
    limits = c(
      0,
      1000
    ),
    breaks = c(
      100,
      500,
      1000
    ),
    name = expression(
      "|"*Delta~"target degree"*"|"
    )
  ) +
  ggnewscale::new_scale_fill() +
  ggnewscale::new_scale("size") +
  geom_point(
    aes(
      x = "Differential\nexpression",
      size = log10padj,
      fill = log2FoldChange
    ),
    shape = 21,
    colour = "grey55",
    stroke = 0.6,
    na.rm = TRUE
  ) +
  scale_fill_gradient2(
    low = "#5E4FA2",
    mid = "#FFFFFF",
    high = "#F46D43",
    midpoint = 0,
    limits = c(
      -rna_limit,
      rna_limit
    ),
    oob = scales::squish,
    name = expression(
      log[2]~"fold change"
    )
  ) +
  scale_size_continuous(
    range = c(
      1.5,
      6.5
    ),
    name = expression(
      -log[10](padj)
    )
  ) +
  ggnewscale::new_scale_fill() +
  ggnewscale::new_scale("size") +
  geom_point(
    aes(
      x = "TF motif\nfootprints",
      size = absolute_footprint_delta,
      fill = footprint_delta
    ),
    shape = 21,
    colour = "grey55",
    stroke = 0.6,
    na.rm = TRUE
  ) +
  scale_fill_gradient2(
    low = "#5E4FA2",
    mid = "#FFFFFF",
    high = "#F46D43",
    midpoint = 0,
    limits = c(
      -footprint_limit,
      footprint_limit
    ),
    name = expression(
      Delta~"footprint score"
    )
  ) +
  scale_size_continuous(
    range = c(
      1.5,
      6.5
    ),
    name = expression(
      "|"*Delta~"footprint score"*"|"
    )
  ) +
  facet_grid(
    rows = vars(
      expression_category
    ),
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_x_discrete(
    limits = c(
      "GRN\nconnectivity",
      "Differential\nexpression",
      "TF motif\nfootprints"
    )
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    axis.text.x = element_text(
      colour = "black",
      angle = 48,
      hjust = 1,
      vjust = 1,
      size = 10
    ),
    axis.text.y = element_text(
      colour = "black",
      size = 10
    ),
    axis.ticks = element_blank(),
    panel.grid.major = element_line(
      colour = "grey80",
      linewidth = 0.45
    ),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(
      colour = "black",
      linewidth = 0.9,
      fill = NA
    ),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(
      angle = 90,
      colour = "black",
      size = 11,
      margin = margin(
        r = 10
      )
    ),
    panel.spacing.y = grid::unit(
      0,
      "pt"
    ),
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(
      size = 10
    ),
    legend.text = element_text(
      size = 9
    ),
    plot.margin = margin(
      8,
      8,
      8,
      8
    )
  )

pdf_file <- file.path(
  figure_dir,
  "Figure1H_TF_summary.pdf"
)

png_file <- file.path(
  figure_dir,
  "Figure1H_TF_summary.png"
)

ggsave(
  filename = pdf_file,
  plot = p,
  width = 7.2,
  height = 10.2,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = png_file,
  plot = p,
  width = 7.2,
  height = 10.2,
  units = "in",
  dpi = 600,
  bg = "white"
)

source_data <- copy(
  plot_df
)

source_data[
  ,
  TF := as.character(TF)
]

source_data[
  ,
  expression_category :=
    as.character(
      expression_category
    )
]

setorder(
  source_data,
  display_order
)

fwrite(
  source_data,
  file.path(
    source_dir,
    "Figure1H_TF_summary.tsv"
  ),
  sep = "\t"
)

cat("\nSelected TF summary:\n")

print(
  source_data[
    ,
    .(
      TF,
      expression_category,
      degree_change,
      log2FoldChange,
      padj,
      footprint_delta,
      direction
    )
  ]
)

cat("\nSaved:\n")
cat("  ", pdf_file, "\n", sep = "")
cat("  ", png_file, "\n", sep = "")
cat(
  "  ",
  file.path(
    source_dir,
    "Figure1H_TF_summary.tsv"
  ),
  "\n",
  sep = ""
)
