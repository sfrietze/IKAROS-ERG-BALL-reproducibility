#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(circlize)
  library(ComplexHeatmap)
  library(ggplot2)
  library(ggseqlogo)
  library(grid)
  library(SummarizedExperiment)
  library(TFBSTools)
})

bundle_file <- "output/figure4_chromatin/motifs/Figure4E_motif_cluster_bundle.rds"
out_dir <- "output/figure4_chromatin/motifs"

if (!file.exists(bundle_file)) {
  stop("Missing motif bundle: ", bundle_file)
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

B <- readRDS(bundle_file)
se_sel <- B$se_sel

motif_names <- c(
  "FOSL1::JUN(var.2)",
  "ETV2",
  "ELK4",
  "SNAI2",
  "SPI1",
  "KLF6",
  "IRF2",
  "IRF1",
  "RELA",
  "IRF6",
  "SPI1",
  "RUNX1",
  "BATF::JUN",
  "EWSR1-FLI1",
  "ERG",
  "IRF8",
  "STAT3",
  "RELA",
  "STAT1::STAT2"
)

display_labels <- c(
  "AP1: FOSL1::JUN",
  "ETS: ETV2",
  "ETS: ELK4",
  "SNAIL: SNAI2",
  "ETS: SPI1",
  "KLF/SP: KLF6",
  "IRF: IRF2",
  "IRF: IRF1",
  "NFkB: RELA",
  "IRF: IRF6",
  "ETS: SPI1",
  "RUNX: RUNX1",
  "AP1: BATF::JUN",
  "ETS: FLI1",
  "ETS: ERG",
  "IRF: IRF8",
  "STAT: STAT3",
  "NFkB: RELA",
  "STAT: STAT1::STAT2"
)

cluster_ids <- c(
  1, 1, 1,
  2, 2, 2,
  3, 3, 3, 3,
  4, 4,
  5, 5, 5,
  6, 6, 6, 6
)

group_order <- c(
  "IKAROS_CON_only",
  "IKAROS_IK1_only",
  "IKAROS_shared",
  "ERG_CON_only",
  "ERG_IK1_only",
  "ERG_shared"
)

available_motifs <- as.character(rowData(se_sel)$motif.name)
motif_index <- match(motif_names, available_motifs)

if (anyNA(motif_index)) {
  stop(
    "Missing motifs: ",
    paste(motif_names[is.na(motif_index)], collapse = ", ")
  )
}

missing_groups <- setdiff(group_order, colnames(se_sel))

if (length(missing_groups)) {
  stop(
    "Missing groups: ",
    paste(missing_groups, collapse = ", ")
  )
}

se_rep <- se_sel[
  motif_index,
  group_order,
  drop = FALSE
]

if (!"log2enr" %in% assayNames(se_rep)) {
  stop("Assay 'log2enr' not found in motif bundle.")
}

enrichment <- assay(se_rep, "log2enr")

enrichment[enrichment > 1] <- 1
enrichment[enrichment < -1] <- -1

rownames(enrichment) <- display_labels

make_published_hclust <- function(labels) {
  merge_matrix <- matrix(
    integer(),
    nrow = 0,
    ncol = 2
  )

  heights <- numeric()

  add_merge <- function(left, right, height) {
    merge_matrix <<- rbind(
      merge_matrix,
      c(left, right)
    )

    heights <<- c(
      heights,
      height
    )

    nrow(merge_matrix)
  }

  leaf <- function(i) {
    -as.integer(i)
  }

  c1_pair <- add_merge(
    leaf(2),
    leaf(3),
    0.12
  )

  c1 <- add_merge(
    leaf(1),
    c1_pair,
    0.25
  )

  c2_pair <- add_merge(
    leaf(5),
    leaf(6),
    0.12
  )

  c2 <- add_merge(
    leaf(4),
    c2_pair,
    0.27
  )

  c3_left <- add_merge(
    leaf(7),
    leaf(8),
    0.10
  )

  c3_right <- add_merge(
    leaf(9),
    leaf(10),
    0.11
  )

  c3 <- add_merge(
    c3_left,
    c3_right,
    0.28
  )

  c4 <- add_merge(
    leaf(11),
    leaf(12),
    0.12
  )

  c5_pair <- add_merge(
    leaf(14),
    leaf(15),
    0.10
  )

  c5 <- add_merge(
    leaf(13),
    c5_pair,
    0.25
  )

  c6_bottom <- add_merge(
    leaf(18),
    leaf(19),
    0.08
  )

  c6_middle <- add_merge(
    leaf(17),
    c6_bottom,
    0.17
  )

  c6 <- add_merge(
    leaf(16),
    c6_middle,
    0.28
  )

  c12 <- add_merge(
    c1,
    c2,
    0.55
  )

  c34 <- add_merge(
    c3,
    c4,
    0.58
  )

  c56 <- add_merge(
    c5,
    c6,
    0.60
  )

  c1234 <- add_merge(
    c12,
    c34,
    0.85
  )

  add_merge(
    c1234,
    c56,
    1.00
  )

  hc <- list(
    merge = merge_matrix,
    height = heights,
    order = seq_along(labels),
    labels = labels,
    method = "complete",
    call = match.call(),
    dist.method = "euclidean"
  )

  class(hc) <- "hclust"

  hc
}

published_dendrogram <- as.dendrogram(
  make_published_hclust(
    display_labels
  )
)

pfm_index <- match(
  motif_names,
  as.character(rowData(se_sel)$motif.name)
)

if (anyNA(pfm_index)) {
  stop(
    "Missing motif PFMs: ",
    paste(
      motif_names[is.na(pfm_index)],
      collapse = ", "
    )
  )
}

logo_dir <- tempfile(
  "Figure4E_logos_"
)

dir.create(logo_dir)

logo_files <- character(
  length(motif_names)
)

for (i in seq_along(motif_names)) {
  motif_matrix <- TFBSTools::Matrix(
    rowData(se_sel)$motif.pfm[[pfm_index[i]]]
  )

  motif_matrix <- motif_matrix[
    c("A", "C", "G", "T"),
    ,
    drop = FALSE
  ]

  logo_plot <- ggseqlogo(
    motif_matrix,
    method = "bits"
  ) +
    theme_void() +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(
        0,
        0,
        0,
        0
      )
    )

  logo_files[i] <- file.path(
    logo_dir,
    sprintf(
      "logo_%02d.png",
      i
    )
  )

  ggsave(
    logo_files[i],
    logo_plot,
    width = 1.05,
    height = 0.30,
    units = "in",
    dpi = 180,
    bg = "transparent"
  )
}

family <- sub(
  ":.*$",
  "",
  display_labels
)

family_colors <- c(
  AP1 = "#E31A1C",
  ETS = "#1F78B4",
  SNAIL = "#7570B3",
  "KLF/SP" = "#A6CEE3",
  IRF = "#6A3D9A",
  NFkB = "#FF7F00",
  RUNX = "#E7298A",
  STAT = "#B15928"
)

label_colors <- unname(
  family_colors[
    family
  ]
)

label_colors[
  is.na(label_colors)
] <- "black"

row_annotation <- rowAnnotation(
  Label = anno_text(
    display_labels,
    just = "right",
    gp = gpar(
      fontsize = 8,
      col = label_colors
    ),
    width = max_text_width(
      display_labels,
      gp = gpar(
        fontsize = 8
      )
    ) + unit(
      2,
      "mm"
    )
  ),
  Logo = anno_image(
    logo_files,
    border = FALSE,
    space = unit(
      0.2,
      "mm"
    ),
    width = unit(
      26,
      "mm"
    )
  ),
  annotation_name = NULL,
  gap = unit(
    1.5,
    "mm"
  )
)

heatmap_colors <- colorRamp2(
  c(
    -1,
    -0.5,
    0,
    0.5,
    1
  ),
  c(
    "#313695",
    "#74ADD1",
    "#F7F7F7",
    "#FDAE61",
    "#A50026"
  )
)

cluster_factor <- factor(
  cluster_ids,
  levels = 1:6
)

ht <- Heatmap(
  enrichment,
  name = "enrichment",
  col = heatmap_colors,
  cluster_rows = published_dendrogram,
  cluster_columns = FALSE,
  row_split = 6,
  cluster_row_slices = FALSE,
  row_gap = unit(
    2.5,
    "mm"
  ),
  left_annotation = row_annotation,
  show_row_names = FALSE,
  show_row_dend = TRUE,
  row_dend_width = unit(
    16,
    "mm"
  ),
  show_column_names = TRUE,
  column_names_rot = 45,
  column_names_gp = gpar(
    fontsize = 8
  ),
  border = TRUE,
  rect_gp = gpar(
    col = "black",
    lwd = 0.35
  ),
  heatmap_legend_param = list(
    title = "enrichment\n(log2)",
    at = c(
      -1,
      -0.5,
      0,
      0.5,
      1
    ),
    labels = c(
      "-1",
      "-0.5",
      "0",
      "0.5",
      "1"
    ),
    legend_height = unit(
      28,
      "mm"
    )
  )
)

source_data <- data.frame(
  cluster = cluster_ids,
  display_label = display_labels,
  motif_name = motif_names,
  enrichment,
  check.names = FALSE
)

write.table(
  source_data,
  file.path(
    out_dir,
    "Figure4E_motif_cluster_source_data.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

pdf(
  file.path(
    out_dir,
    "Figure4E_motif_cluster_enrichment.pdf"
  ),
  width = 6.7,
  height = 7.5,
  useDingbats = FALSE
)

draw(
  ht,
  heatmap_legend_side = "right",
  padding = unit(
    c(
      4,
      4,
      4,
      4
    ),
    "mm"
  )
)

dev.off()

png(
  file.path(
    out_dir,
    "Figure4E_motif_cluster_enrichment.png"
  ),
  width = 6.7,
  height = 7.5,
  units = "in",
  res = 300
)

draw(
  ht,
  heatmap_legend_side = "right",
  padding = unit(
    c(
      4,
      4,
      4,
      4
    ),
    "mm"
  )
)

dev.off()

unlink(
  logo_dir,
  recursive = TRUE
)

cat(
  "Rows:",
  nrow(enrichment),
  "\n"
)

cat(
  "Clusters:",
  length(unique(cluster_ids)),
  "\n"
)

cat(
  "Groups:",
  paste(
    colnames(enrichment),
    collapse = ", "
  ),
  "\n"
)
