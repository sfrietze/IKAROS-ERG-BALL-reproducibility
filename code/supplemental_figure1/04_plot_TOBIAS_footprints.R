suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(GenomicRanges)
  library(ggplot2)
  library(ggseqlogo)
  library(grid)
  library(patchwork)
  library(readr)
  library(rtracklayer)
  library(tibble)
})

bed_dir <- paste0(
  "/slipstream/home/joeboyd/R/IKdata_TOBIAS_analysis/",
  "output_BINDetect_Combined.all"
)

bigwig_files <- c(
  MXP5_CON = paste0(
    "/slipstream_old/home/sethandy/projects/BALL/NAR_final/",
    "data/merged_corrected/MXP5_GFP/",
    "MXP5_GFP_merged_corrected.bw"
  ),
  MXP5_IK1 = paste0(
    "/slipstream_old/home/sethandy/projects/BALL/NAR_final/",
    "data/merged_corrected/MXP5_IK/",
    "MXP5_IK_merged_corrected.bw"
  ),
  PDX2_CON = paste0(
    "/slipstream_old/home/sethandy/projects/BALL/NAR_final/",
    "data/merged_corrected/PDX2_GFP/",
    "PDX2_GFP_merged_corrected.bw"
  ),
  PDX2_IK1 = paste0(
    "/slipstream_old/home/sethandy/projects/BALL/NAR_final/",
    "data/merged_corrected/PDX2_IK/",
    "PDX2_IK_merged_corrected.bw"
  )
)

tobias_file <- "data/tobias/bindetect_results.txt"

figure_dir <- "output/supplemental_figure1/figures"
source_dir <- "output/supplemental_figure1/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

tf_info <- tribble(
  ~TF,      ~source_gene, ~folder,                                                               ~motif,
  "IKAROS", "IKZF1",      "IKAROS_manual_perfect_AACAGGAA_2",                                   "AACAGGAA",
  "TEAD4",  "TEAD4",      "TEAD4TEATropoblast-Tead4-ChIP-SeqGSE37350Homer_CCWGGAATGY_2",        "CCWGGAATGY",
  "ZEB2",   "ZEB2",       "ZEB2ZfSNU398-ZEB2-ChIP-SeqGSE103048Homer_GNMCAGGTGTGC",              "GNMCAGGTGTGC",
  "KLF6",   "KLF6",       "KLF6ZfPDAC-KLF6-ChIP-SeqGSE64557Homer_MKGGGYGTGGCC",                 "MKGGGYGTGGCC"
)

if (!file.exists(tobias_file)) {
  stop("Missing TOBIAS results: ", tobias_file)
}

missing_bigwigs <- bigwig_files[!file.exists(bigwig_files)]

if (length(missing_bigwigs) > 0L) {
  stop(
    "Missing corrected bigWig files:\n",
    paste(missing_bigwigs, collapse = "\n")
  )
}

tf_info <- tf_info %>%
  mutate(
    bed_file = file.path(
      bed_dir,
      folder,
      "beds",
      paste0(folder, "_Combined_GFP_bound.bed")
    )
  )

missing_beds <- tf_info$bed_file[!file.exists(tf_info$bed_file)]

if (length(missing_beds) > 0L) {
  stop(
    "Missing BINDetect BED files:\n",
    paste(missing_beds, collapse = "\n")
  )
}

tobias <- fread(tobias_file)

required_columns <- c(
  "output_prefix",
  "name",
  "motif_id",
  "Combined_GFP_Combined_IK_change",
  "Combined_GFP_Combined_IK_pvalue"
)

missing_columns <- setdiff(
  required_columns,
  names(tobias)
)

if (length(missing_columns) > 0L) {
  stop(
    "Missing columns in BINDetect results: ",
    paste(missing_columns, collapse = ", ")
  )
}

selected_results <- tribble(
  ~TF,      ~output_prefix,
  "IKAROS", "IKAROS_manual_perfect_AACAGGAA_2",
  "TEAD4",  "TEAD4TEATropoblast-Tead4-ChIP-SeqGSE37350Homer_CCWGGAATGY_2",
  "ZEB2",   "ZEB2ZfSNU398-ZEB2-ChIP-SeqGSE103048Homer_GNMCAGGTGTGC",
  "KLF6",   "KLF6ZfPDAC-KLF6-ChIP-SeqGSE64557Homer_MKGGGYGTGGCC"
)

tf_info <- tf_info %>%
  left_join(
    selected_results,
    by = "TF"
  ) %>%
  left_join(
    as_tibble(tobias) %>%
      transmute(
        output_prefix = as.character(output_prefix),
        bindetect_name = as.character(name),
        motif_id = as.character(motif_id),
        pvalue = as.numeric(
          Combined_GFP_Combined_IK_pvalue
        ),
        score_change = as.numeric(
          Combined_GFP_Combined_IK_change
        ),
        direction = if_else(
          score_change > 0,
          "Activated",
          "Inhibited"
        )
      ),
    by = "output_prefix"
  )

if (any(is.na(tf_info$pvalue))) {
  stop(
    "Missing BINDetect results for: ",
    paste(
      tf_info$TF[is.na(tf_info$pvalue)],
      collapse = ", "
    )
  )
}

print(
  tf_info %>%
    select(
      TF,
      source_gene,
      pvalue,
      score_change,
      direction
    )
)

flank <- 60L
window_width <- 2L * flank + 1L

condition_colors <- c(
  CON = "#9CCBE7",
  IK1 = "#075AA8"
)

iupac_map <- list(
  A = c(A = 1, C = 0, G = 0, T = 0),
  C = c(A = 0, C = 1, G = 0, T = 0),
  G = c(A = 0, C = 0, G = 1, T = 0),
  T = c(A = 0, C = 0, G = 0, T = 1),
  R = c(A = 0.5, C = 0, G = 0.5, T = 0),
  Y = c(A = 0, C = 0.5, G = 0, T = 0.5),
  S = c(A = 0, C = 0.5, G = 0.5, T = 0),
  W = c(A = 0.5, C = 0, G = 0, T = 0.5),
  K = c(A = 0, C = 0, G = 0.5, T = 0.5),
  M = c(A = 0.5, C = 0.5, G = 0, T = 0),
  B = c(A = 0, C = 1 / 3, G = 1 / 3, T = 1 / 3),
  D = c(A = 1 / 3, C = 0, G = 1 / 3, T = 1 / 3),
  H = c(A = 1 / 3, C = 1 / 3, G = 0, T = 1 / 3),
  V = c(A = 1 / 3, C = 1 / 3, G = 1 / 3, T = 0),
  N = c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)
)

iupac_to_ppm <- function(sequence) {
  chars <- strsplit(
    toupper(sequence),
    "",
    fixed = TRUE
  )[[1]]

  unsupported <- setdiff(unique(chars), names(iupac_map))

  if (length(unsupported) > 0L) {
    stop(
      "Unsupported IUPAC characters in ",
      sequence,
      ": ",
      paste(unsupported, collapse = ", ")
    )
  }

  ppm <- do.call(
    cbind,
    lapply(chars, function(x) iupac_map[[x]])
  )

  rownames(ppm) <- c("A", "C", "G", "T")
  colnames(ppm) <- seq_len(ncol(ppm))

  ppm
}

make_logo_plot <- function(sequence) {
  ggseqlogo(
    iupac_to_ppm(sequence),
    method = "prob",
    seq_type = "dna"
  ) +
    theme_void() +
    theme(
      plot.margin = margin(0, 2, 0, 2)
    )
}

extract_bigwig_matrix <- function(bigwig_file, regions) {
  signal <- import(
    BigWigFile(bigwig_file),
    which = regions,
    as = "NumericList"
  )

  if (length(signal) != length(regions)) {
    stop(
      "Signal interval count does not match requested regions: ",
      bigwig_file
    )
  }

  observed_widths <- lengths(signal)

  if (!all(observed_widths == window_width)) {
    stop(
      "Unexpected signal widths in ",
      bigwig_file,
      ". Expected ",
      window_width,
      "; observed ",
      paste(sort(unique(observed_widths)), collapse = ", ")
    )
  }

  signal_matrix <- do.call(
    rbind,
    lapply(signal, as.numeric)
  )

  if (
    nrow(signal_matrix) != length(regions) ||
    ncol(signal_matrix) != window_width
  ) {
    stop(
      "Unexpected signal matrix dimensions for ",
      bigwig_file
    )
  }

  minus_rows <- which(
    as.character(strand(regions)) == "-"
  )

  if (length(minus_rows) > 0L) {
    signal_matrix[minus_rows, ] <- signal_matrix[
      minus_rows,
      ncol(signal_matrix):1,
      drop = FALSE
    ]
  }

  signal_matrix
}

make_tf_profile <- function(tf_row) {
  tf_label <- tf_row$TF[[1]]
  bed_file <- tf_row$bed_file[[1]]

  message("Processing ", tf_label)

  bed <- fread(
    bed_file,
    header = FALSE,
    sep = "\t"
  )

  if (ncol(bed) < 6L) {
    stop("BED file has fewer than six columns: ", bed_file)
  }

  tfbs <- GRanges(
    seqnames = as.character(bed[[1]]),
    ranges = IRanges(
      start = as.integer(bed[[2]]) + 1L,
      end = as.integer(bed[[3]])
    ),
    strand = as.character(bed[[6]])
  )

  tfbs <- tfbs[
    width(tfbs) > 0L &
      as.character(strand(tfbs)) %in% c("+", "-")
  ]

  if (length(tfbs) == 0L) {
    stop("No valid sites remained for ", tf_label)
  }

  windows <- resize(
    resize(
      tfbs,
      width = 1L,
      fix = "center"
    ),
    width = window_width,
    fix = "center"
  )

  message("  Bound sites: ", length(windows))

  sample_profiles <- lapply(
    names(bigwig_files),
    function(sample_name) {
      message("  Extracting ", sample_name)

      signal_matrix <- extract_bigwig_matrix(
        bigwig_file = bigwig_files[[sample_name]],
        regions = windows
      )

      tibble(
        TF = tf_label,
        Position = -flank:flank,
        Signal = colMeans(signal_matrix, na.rm = TRUE),
        Sample = sample_name,
        n_sites = length(windows)
      )
    }
  ) %>%
    bind_rows() %>%
    mutate(
      CellLine = case_when(
        grepl("^MXP5_", Sample) ~ "MXP5",
        grepl("^PDX2_", Sample) ~ "PDX2",
        TRUE ~ NA_character_
      ),
      Condition = case_when(
        grepl("_CON$", Sample) ~ "CON",
        grepl("_IK1$", Sample) ~ "IK1",
        TRUE ~ NA_character_
      )
    )

  if (
    any(is.na(sample_profiles$CellLine)) ||
    any(is.na(sample_profiles$Condition))
  ) {
    stop("Could not parse sample labels for ", tf_label)
  }

  combined_profile <- sample_profiles %>%
    group_by(
      TF,
      Position,
      Condition
    ) %>%
    summarise(
      Signal = mean(Signal, na.rm = TRUE),
      n_sites = n_sites[1],
      .groups = "drop"
    ) %>%
    mutate(
      source_gene = tf_row$source_gene[[1]],
      motif = tf_row$motif[[1]],
      pvalue = tf_row$pvalue[[1]],
      score_change = tf_row$score_change[[1]],
      direction = tf_row$direction[[1]]
    )

  list(
    cell_line = sample_profiles,
    combined = combined_profile
  )
}

profile_results <- lapply(
  seq_len(nrow(tf_info)),
  function(i) {
    make_tf_profile(tf_info[i, ])
  }
)

cell_line_profiles <- bind_rows(
  lapply(profile_results, `[[`, "cell_line")
)

profiles <- bind_rows(
  lapply(profile_results, `[[`, "combined")
)

tf_levels <- c(
  "IKAROS",
  "TEAD4",
  "ZEB2",
  "KLF6"
)

profiles <- profiles %>%
  mutate(
    TF = factor(TF, levels = tf_levels),
    Condition = factor(
      Condition,
      levels = c("CON", "IK1")
    )
  )

cell_line_profiles <- cell_line_profiles %>%
  mutate(
    TF = factor(TF, levels = tf_levels),
    CellLine = factor(
      CellLine,
      levels = c("MXP5", "PDX2")
    ),
    Condition = factor(
      Condition,
      levels = c("CON", "IK1")
    )
  )

profile_file <- file.path(
  source_dir,
  "FigureS1D_aggregate_footprint_profiles.csv"
)

cell_line_file <- file.path(
  source_dir,
  "FigureS1D_cell_line_footprint_profiles.csv"
)

metadata_file <- file.path(
  source_dir,
  "FigureS1D_aggregate_footprint_metadata.csv"
)

write_csv(profiles, profile_file)
write_csv(cell_line_profiles, cell_line_file)
write_csv(tf_info, metadata_file)

make_footprint_plot <- function(tf_label) {
  ggplot(
    filter(profiles, TF == tf_label),
    aes(
      x = Position,
      y = Signal,
      color = Condition,
      group = Condition
    )
  ) +
    geom_line(
      linewidth = 0.8,
      lineend = "round"
    ) +
    facet_wrap(
      ~TF,
      nrow = 1
    ) +
    scale_color_manual(
      values = condition_colors,
      breaks = c("CON", "IK1"),
      drop = FALSE
    ) +
    scale_x_continuous(
      limits = c(-63, 63),
      breaks = c(-60, -30, 0, 30, 60),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      x = NULL,
      y = NULL,
      color = "Condition"
    ) +
    theme_classic(base_size = 10) +
    theme(
      panel.border = element_rect(
        fill = NA,
        color = "black",
        linewidth = 0.7
      ),
      strip.background = element_rect(
        fill = "grey95",
        color = "black",
        linewidth = 0.7
      ),
      strip.text = element_text(
        size = 10,
        margin = margin(1, 1, 1, 1)
      ),
      axis.line = element_blank(),
      axis.ticks = element_line(
        color = "black",
        linewidth = 0.7
      ),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text = element_text(
        color = "black",
        size = 9
      ),
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 10),
      legend.key.height = unit(10, "pt"),
      legend.key.width = unit(18, "pt"),
      plot.margin = margin(0, 3, 0, 3)
    )
}

make_pvalue_plot <- function(pvalue) {
  ggplot() +
    annotate(
      "text",
      x = 0.5,
      y = 0.5,
      label = paste0(
        "p = ",
        formatC(
          pvalue,
          format = "E",
          digits = 2
        )
      ),
      size = 4.1
    ) +
    xlim(0, 1) +
    ylim(0, 1) +
    theme_void() +
    theme(
      plot.margin = margin(0, 0, 0, 0)
    )
}

make_complete_panel <- function(tf_label, show_legend = FALSE) {
  info <- tf_info %>%
    filter(TF == tf_label)

  footprint <- make_footprint_plot(tf_label)

  if (!show_legend) {
    footprint <- footprint +
      theme(legend.position = "none")
  }

  wrap_plots(
    make_logo_plot(info$motif[[1]]),
    make_pvalue_plot(info$pvalue[[1]]),
    footprint,
    ncol = 1,
    heights = c(0.18, 0.09, 0.73)
  )
}

p_ikaros <- make_complete_panel("IKAROS")
p_tead4 <- make_complete_panel("TEAD4", show_legend = TRUE)
p_zeb2 <- make_complete_panel("ZEB2")
p_klf6 <- make_complete_panel("KLF6")

panel_grid <- wrap_plots(
  p_ikaros,
  p_tead4,
  p_zeb2,
  p_klf6,
  ncol = 2,
  nrow = 2
)

shared_y <- wrap_elements(
  full = textGrob(
    "Corrected ATAC-seq signal",
    rot = 90,
    gp = gpar(fontsize = 12)
  )
)

shared_x <- wrap_elements(
  full = textGrob(
    "base pairs (bp) from center",
    gp = gpar(fontsize = 12)
  )
)

final_plot <- wrap_plots(
  shared_y,
  panel_grid,
  plot_spacer(),
  shared_x,
  design = "
    AB
    CD
  ",
  widths = c(0.075, 1),
  heights = c(1, 0.055)
)

pdf_file <- file.path(
  figure_dir,
  "FigureS1D_TOBIAS_aggregate_footprints.pdf"
)

png_file <- file.path(
  figure_dir,
  "FigureS1D_TOBIAS_aggregate_footprints.png"
)

ggsave(
  filename = pdf_file,
  plot = final_plot,
  width = 7.2,
  height = 7.2,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = png_file,
  plot = final_plot,
  width = 7.2,
  height = 7.2,
  units = "in",
  dpi = 300,
  bg = "white"
)


table_s5 <- tobias %>%
  as_tibble() %>%
  transmute(
    TF = toupper(
      sub(
        "[(:_].*$",
        "",
        as.character(name)
      )
    ),
    motif_name = as.character(name),
    motif_id = as.character(motif_id),
    output_prefix = as.character(output_prefix),
    total_tfbs = as.integer(total_tfbs),
    control_mean_score = as.numeric(
      Combined_GFP_mean_score
    ),
    control_bound_sites = as.integer(
      Combined_GFP_bound
    ),
    IK1_mean_score = as.numeric(
      Combined_IK_mean_score
    ),
    IK1_bound_sites = as.integer(
      Combined_IK_bound
    ),
    footprint_score_change = as.numeric(
      Combined_GFP_Combined_IK_change
    ),
    pvalue = as.numeric(
      Combined_GFP_Combined_IK_pvalue
    ),
    direction = if_else(
      footprint_score_change > 0,
      "Activated",
      "Inhibited"
    )
  ) %>%
  arrange(
    direction,
    pvalue
  )

table_s5_file <- file.path(
  "output",
  "supplemental_tables",
  "TableS5_TOBIAS_footprinting_results.tsv.gz"
)

dir.create(
  dirname(table_s5_file),
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  as.data.table(table_s5),
  table_s5_file,
  sep = "\t"
)

cat("\nSaved:\n")
cat("  ", pdf_file, "\n", sep = "")
cat("  ", png_file, "\n", sep = "")
cat("  ", profile_file, "\n", sep = "")
cat("  ", cell_line_file, "\n", sep = "")
cat("  ", metadata_file, "\n", sep = "")
