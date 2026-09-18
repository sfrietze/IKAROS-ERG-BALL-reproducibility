#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

outdir <- "output/figure7/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_normalized_counts.tsv.gz"
)

meta_file <- paste0(
  "data/figure7/D2MR73_ERG_rescue/",
  "D2MR73_metadata.tsv"
)

integration_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_IK1_ERG_CRISPRi_ERG_rescue_integration.tsv.gz"
)

deg_files <- c(
  DOX_vs_control = paste0(
    "output/figure7/source_data/",
    "Figure7_ERG_rescue_DESeq2_DOX_vs_control.tsv.gz"
  ),

  OHT_low_vs_control = paste0(
    "output/figure7/source_data/",
    "Figure7_ERG_rescue_DESeq2_OHT_low_vs_control.tsv.gz"
  ),

  OHT_high_vs_control = paste0(
    "output/figure7/source_data/",
    "Figure7_ERG_rescue_DESeq2_OHT_high_vs_control.tsv.gz"
  ),

  DOX_OHT_low_vs_DOX = paste0(
    "output/figure7/source_data/",
    "Figure7_ERG_rescue_DESeq2_DOX_OHT_low_vs_DOX.tsv.gz"
  ),

  DOX_OHT_high_vs_DOX = paste0(
    "output/figure7/source_data/",
    "Figure7_ERG_rescue_DESeq2_DOX_OHT_high_vs_DOX.tsv.gz"
  ),

  DOX_OHT_high_vs_low = paste0(
    "output/figure7/source_data/",
    "Figure7_ERG_rescue_DESeq2_DOX_OHT_high_vs_low.tsv.gz"
  )
)

stopifnot(
  file.exists(counts_file),
  file.exists(meta_file),
  file.exists(integration_file),
  all(file.exists(deg_files))
)

counts <- fread(counts_file)
meta <- fread(meta_file)
integration <- fread(integration_file)

## ------------------------------------------------------------
## Build union of DEGs across all rescue contrasts
## ------------------------------------------------------------

deg_list <- list()

for (nm in names(deg_files)) {

  z <- fread(deg_files[[nm]])

  stopifnot(
    all(c(
      "gene_name",
      "log2FoldChange",
      "padj"
    ) %in% names(z))
  )

  z <- z[
    !is.na(gene_name) &
      gene_name != "" &
      !is.na(padj) &
      padj < 0.05 &
      abs(log2FoldChange) > 1
  ]

  if (nrow(z) > 0L) {

    deg_list[[nm]] <- z[
      ,
      .(
        gene_name,
        contrast = nm,
        log2FoldChange,
        padj
      )
    ]
  }
}

deg_long <- rbindlist(
  deg_list,
  use.names = TRUE,
  fill = TRUE
)

deg_genes <- unique(
  deg_long$gene_name
)

cat("\n===== UNION OF RESCUE DEGs =====\n")
cat("Genes:", length(deg_genes), "\n")

print(
  deg_long[
    ,
    .N,
    by = contrast
  ][
    order(-N)
  ]
)

## ------------------------------------------------------------
## Restrict normalized-count matrix
## ------------------------------------------------------------

d <- counts[
  gene_name %chin% deg_genes
]

sample_order <- c(
  ## no DOX
  "D2MR73_1",
  "D2MR73_7",
  "D2MR73_13",

  "D2MR73_2",
  "D2MR73_8",
  "D2MR73_14",

  "D2MR73_5",
  "D2MR73_11",
  "D2MR73_17",

  ## DOX
  "D2MR73_4",
  "D2MR73_10",
  "D2MR73_16",

  "D2MR73_3",
  "D2MR73_9",
  "D2MR73_15",

  "D2MR73_6",
  "D2MR73_12",
  "D2MR73_18"
)

stopifnot(
  all(sample_order %in% names(d))
)

mat <- as.matrix(
  d[
    ,
    ..sample_order
  ]
)

rownames(mat) <- d$gene_name

storage.mode(mat) <- "numeric"

## ------------------------------------------------------------
## log2 transform then row z-score
## ------------------------------------------------------------

mat_log <- log2(
  mat + 1
)

row_sd <- apply(
  mat_log,
  1,
  sd,
  na.rm = TRUE
)

keep <- is.finite(row_sd) &
  row_sd > 0

mat_log <- mat_log[
  keep,
  ,
  drop = FALSE
]

mat_z <- t(
  scale(
    t(mat_log)
  )
)

mat_z[
  mat_z > 2.5
] <- 2.5

mat_z[
  mat_z < -2.5
] <- -2.5

## ------------------------------------------------------------
## Column annotations
## ------------------------------------------------------------

meta <- meta[
  match(
    sample_order,
    sample_id
  )
]

stopifnot(
  identical(
    meta$sample_id,
    sample_order
  )
)

cat("\n===== HEATMAP COLUMN ORDER =====\n")
print(
  meta[
    ,
    .(
      sample_id,
      replicate,
      DOX,
      OHT,
      OHT_dose,
      condition
    )
  ]
)

meta[
  ,
  condition_label := factor(
    condition,
    levels = c(
      "control",
      "DOX",
      "OHT_low",
      "DOX_OHT_low",
      "OHT_high",
      "DOX_OHT_high"
    ),
    labels = c(
      "Control",
      "DOX",
      "OHT low",
      "DOX + OHT low",
      "OHT high",
      "DOX + OHT high"
    )
  )
]


## ------------------------------------------------------------
## Mechanistic row clustering
##
## IMPORTANT:
## Cluster genes using SIX CONDITION MEANS rather than all
## 18 replicate columns.
##
## This reduces replicate-specific noise in row ordering while
## preserving all individual replicates in the displayed heatmap.
##
## Conditions:
##   no DOX: none -> low -> high OHT
##   DOX:    none -> low -> high OHT
## ------------------------------------------------------------

condition_levels <- c(
  "Control",
  "OHT low",
  "OHT high",
  "DOX",
  "DOX + OHT low",
  "DOX + OHT high"
)

stopifnot(
  all(condition_levels %in% levels(meta$condition_label))
)

condition_mean_mat <- sapply(
  condition_levels,
  function(cond) {

    ii <- which(
      as.character(meta$condition_label) == cond
    )

    stopifnot(length(ii) == 3L)

    rowMeans(
      mat_log[
        ,
        ii,
        drop = FALSE
      ],
      na.rm = TRUE
    )
  }
)

colnames(condition_mean_mat) <- condition_levels

## Row-scale the six-condition mean profiles for clustering.
condition_mean_z <- t(
  scale(
    t(condition_mean_mat)
  )
)

condition_mean_z[
  !is.finite(condition_mean_z)
] <- 0

## Hierarchical clustering is based ONLY on condition means.
row_hc <- hclust(
  dist(
    condition_mean_z,
    method = "euclidean"
  ),
  method = "ward.D2"
)

## Five broad mechanistic response patterns.
## This is deliberately modest: enough to reveal blocks without
## over-fragmenting thousands of DEGs.
n_pattern_clusters <- 5L

raw_cluster <- cutree(
  row_hc,
  k = n_pattern_clusters
)

## Re-label clusters according to their top-to-bottom dendrogram
## appearance rather than arbitrary cutree numbering.
raw_cluster_order <- unique(
  raw_cluster[
    row_hc$order
  ]
)

cluster_number <- match(
  raw_cluster,
  raw_cluster_order
)

cluster_label <- factor(
  paste0(
    "C",
    cluster_number
  ),
  levels = paste0(
    "C",
    seq_len(
      length(raw_cluster_order)
    )
  )
)

## Explicitly reorder the displayed replicate-level matrix
## according to the condition-mean dendrogram.
row_order_idx <- row_hc$order

mat_z <- mat_z[
  row_order_idx,
  ,
  drop = FALSE
]

mat_log <- mat_log[
  row_order_idx,
  ,
  drop = FALSE
]

condition_mean_mat <- condition_mean_mat[
  row_order_idx,
  ,
  drop = FALSE
]

condition_mean_z <- condition_mean_z[
  row_order_idx,
  ,
  drop = FALSE
]

cluster_label <- cluster_label[
  row_order_idx
]

cat("\n===== CONDITION-MEAN CLUSTERS =====\n")

print(
  data.table(
    cluster = cluster_label
  )[
    ,
    .N,
    by = cluster
  ]
)

cat("\n===== CLUSTER CONDITION-MEAN Z-SCORES =====\n")

cluster_profiles <- data.table(
  cluster = cluster_label,
  condition_mean_z
)[
  ,
  lapply(
    .SD,
    mean,
    na.rm = TRUE
  ),
  by = cluster
]

print(cluster_profiles)

## ------------------------------------------------------------
## Row annotations:
## PDX2 IK1-down + ERG CRISPRi-down module
## ------------------------------------------------------------

erg_module <- integration[
  IK1_class == "Down" &
    ERG_class == "Down",
  unique(gene_name)
]

row_module <- ifelse(
  rownames(mat_z) %in% erg_module,
  "IK1-down + ERG CRISPRi-down",
  "Other rescue DEG"
)

row_module <- factor(
  row_module,
  levels = c(
    "IK1-down + ERG CRISPRi-down",
    "Other rescue DEG"
  )
)

## ------------------------------------------------------------
## Selected labels
## ------------------------------------------------------------

label_genes <- c(
  "ERG",
  "ITGA6",
  "CD34",
  "IL6R",
  "NRP1",
  "INPP4B",
  "PLVAP",
  "SLCO2B1"
)

label_genes <- intersect(
  label_genes,
  rownames(mat_z)
)

## ------------------------------------------------------------
## Colors
## ------------------------------------------------------------

expr_col <- colorRamp2(
  c(
    -2.5,
    0,
    2.5
  ),
  c(
    "#3C78D8",
    "white",
    "#E74C3C"
  )
)

top_ha <- HeatmapAnnotation(
  `DOX` = meta$DOX,
  `OHT dose` = factor(
    meta$OHT_dose,
    levels = c(
      "none",
      "low",
      "high"
    )
  ),

  col = list(
    DOX = c(
      "no" = "grey80",
      "yes" = "grey25"
    ),

    `OHT dose` = c(
      "none" = "white",
      "low" = "grey65",
      "high" = "grey25"
    )
  ),

  annotation_name_gp = gpar(
    fontsize = 8
  ),

  annotation_legend_param = list(
    title_gp = gpar(
      fontface = "bold"
    )
  )
)

left_ha <- rowAnnotation(
  Module = row_module,

  col = list(
    Module = c(
      "IK1-down + ERG CRISPRi-down" =
        "#3C78D8",

      "Other rescue DEG" =
        "grey80"
    )
  ),

  annotation_name_gp = gpar(
    fontsize = 8
  ),

  width = unit(
    3,
    "mm"
  )
)

## ------------------------------------------------------------
## Heatmap
## ------------------------------------------------------------

ht <- Heatmap(
  mat_z,

  name = "Row z-score",

  col = expr_col,

  top_annotation = top_ha,
  left_annotation = left_ha,
cluster_columns = FALSE,

  cluster_rows = FALSE,

  ## Five response-pattern blocks defined using
  ## six-condition mean profiles.
  row_split = cluster_label,

  ## Small gaps make mechanistic response blocks visible.
  row_gap = unit(
    1.2,
    "mm"
  ),

  show_column_dend = FALSE,

  show_row_dend = FALSE,

  show_column_names = FALSE,

  show_row_names = FALSE,

  row_title = NULL,

  row_title_gp = gpar(
    fontsize = 7,
    fontface = "plain"
  ),

  column_title =
    "ERG induction/rescue RNA-seq",

  column_title_gp = gpar(
    fontsize = 12,
    fontface = "bold"
  ),

  column_gap = unit(0, "mm"),

  use_raster = TRUE,

  raster_quality = 2,

  heatmap_legend_param = list(
    title = "Expression",
    at = c(
      -2,
      0,
      2
    )
  )
)

## ------------------------------------------------------------
## Add selected-gene labels as right annotation
## ------------------------------------------------------------

mark_ha <- rowAnnotation(
  mark = anno_mark(
    at = which(
      rownames(mat_z) %in%
        label_genes
    ),

    labels = rownames(mat_z)[
      which(
        rownames(mat_z) %in%
          label_genes
      )
    ],

    labels_gp = gpar(
      fontsize = 8
    ),

    link_width = unit(
      3,
      "mm"
    ),

    padding = unit(
      1,
      "mm"
    )
  ),

  width = unit(
    22,
    "mm"
  )
)

## ------------------------------------------------------------
## Cluster-level condition profiles
##
## For each heatmap row cluster, show mean row-Z score across
## genes for the six experimental conditions.
##
## This summarizes the mechanistic response pattern while the
## heatmap itself retains all replicate-level variability.
## ------------------------------------------------------------

profile_condition_labels <- c(
  "Ctrl",
  "OHT-L",
  "OHT-H",
  "DOX",
  "D+L",
  "D+H"
)

profile_ylim <- c(
  -2.25,
  2.25
)

## ------------------------------------------------------------
## Fixed 1-column x 5-row cluster-profile stack
##
## Equal plot dimensions and equal vertical spacing.
## Profiles are summaries of condition-mean row Z-scores.
## ------------------------------------------------------------

profile_clusters <- levels(cluster_label)

profile_condition_labels <- c(
  "Ctrl",
  "OHT-L",
  "OHT-H",
  "DOX",
  "D+L",
  "D+H"
)

profile_ylim <- c(
  -2.25,
  2.25
)

## Precompute one profile per cluster.
profile_matrix <- vapply(
  profile_clusters,
  function(cl) {

    ii <- which(
      cluster_label == cl
    )

    colMeans(
      condition_mean_z[
        ii,
        ,
        drop = FALSE
      ],
      na.rm = TRUE
    )
  },
  numeric(6)
)

profile_matrix <- t(profile_matrix)

rownames(profile_matrix) <- profile_clusters
colnames(profile_matrix) <- profile_condition_labels

profile_ha <- rowAnnotation(
  `Cluster profiles` = anno_empty(
    width = unit(
      64,
      "mm"
    ),
    border = FALSE
  )
)

final_ht <- ht + mark_ha + profile_ha

## ------------------------------------------------------------
## Draw profile stack after heatmap is rendered
## ------------------------------------------------------------

draw_profile_stack <- function() {

  seekViewport(
    "annotation_Cluster profiles_1"
  )

  pushViewport(
    viewport(
      x = unit(
        0.5,
        "npc"
      ),
      y = unit(
        0.5,
        "npc"
      ),
      width = unit(
        1,
        "npc"
      ),
      height = unit(
        1,
        "npc"
      ),
      layout = grid.layout(
        nrow = 5,
        ncol = 1,
        heights = unit(
          rep(
            1,
            5
          ),
          "null"
        )
      )
    )
  )

  for (ii in seq_along(profile_clusters)) {

    cl <- profile_clusters[ii]

    pushViewport(
      viewport(
        layout.pos.row = ii,
        layout.pos.col = 1
      )
    )

    ## Same plotting rectangle for every cluster
    plot_x0 <- 0.18
    plot_x1 <- 0.95
    plot_y0 <- 0.20
    plot_y1 <- 0.86

    prof <- profile_matrix[
      cl,
      ,
      drop = TRUE
    ]

    prof <- pmax(
      profile_ylim[1],
      pmin(
        profile_ylim[2],
        prof
      )
    )

    x_npc <- seq(
      plot_x0,
      plot_x1,
      length.out = 6
    )

    z_to_npc <- function(z) {
      plot_y0 +
        (
          (z - profile_ylim[1]) /
            diff(profile_ylim)
        ) *
        (plot_y1 - plot_y0)
    }

    y_npc <- vapply(
      prof,
      z_to_npc,
      numeric(1)
    )

    ## axes
    grid.lines(
      x = unit(
        c(plot_x0, plot_x0),
        "npc"
      ),
      y = unit(
        c(plot_y0, plot_y1),
        "npc"
      ),
      gp = gpar(
        col = "black",
        lwd = 0.7
      )
    )

    grid.lines(
      x = unit(
        c(plot_x0, plot_x1),
        "npc"
      ),
      y = unit(
        c(plot_y0, plot_y0),
        "npc"
      ),
      gp = gpar(
        col = "black",
        lwd = 0.7
      )
    )

    ## y ticks
    for (zz in c(-2, 0, 2)) {

      yy <- z_to_npc(zz)

      grid.lines(
        x = unit(
          c(
            plot_x0 - 0.015,
            plot_x0
          ),
          "npc"
        ),
        y = unit(
          c(yy, yy),
          "npc"
        ),
        gp = gpar(
          col = "black",
          lwd = 0.6
        )
      )

      grid.text(
        label = zz,
        x = unit(
          plot_x0 - 0.03,
          "npc"
        ),
        y = unit(
          yy,
          "npc"
        ),
        just = "right",
        gp = gpar(
          fontsize = 6.2
        )
      )
    }

    ## zero reference
    grid.lines(
      x = unit(
        c(plot_x0, plot_x1),
        "npc"
      ),
      y = unit(
        c(
          z_to_npc(0),
          z_to_npc(0)
        ),
        "npc"
      ),
      gp = gpar(
        col = "grey75",
        lwd = 0.6,
        lty = 2
      )
    )

    ## divider between no-DOX and DOX halves
    boundary_x <- mean(
      x_npc[
        c(
          3,
          4
        )
      ]
    )

    grid.lines(
      x = unit(
        c(
          boundary_x,
          boundary_x
        ),
        "npc"
      ),
      y = unit(
        c(
          plot_y0,
          plot_y1
        ),
        "npc"
      ),
      gp = gpar(
        col = "grey80",
        lwd = 0.7,
        lty = 3
      )
    )

    ## profile
    grid.lines(
      x = unit(
        x_npc,
        "npc"
      ),
      y = unit(
        y_npc,
        "npc"
      ),
      gp = gpar(
        col = "black",
        lwd = 1.4
      )
    )

    point_fill <- c(
      "#BDBDBD",
      "#B79AC8",
      "#B79AC8",
      "#8064A2",
      "#5B3C88",
      "#5B3C88"
    )

    grid.points(
      x = unit(
        x_npc,
        "npc"
      ),
      y = unit(
        y_npc,
        "npc"
      ),
      pch = 21,
      size = unit(
        2.2,
        "mm"
      ),
      gp = gpar(
        col = "black",
        fill = point_fill,
        lwd = 0.65
      )
    )

    ## cluster label
    grid.text(
      label = cl,
      x = unit(
        plot_x0,
        "npc"
      ),
      y = unit(
        0.95,
        "npc"
      ),
      just = c(
        "left",
        "top"
      ),
      gp = gpar(
        fontsize = 7,
        fontface = "bold"
      )
    )

    ## x labels only on bottom profile
    if (ii == length(profile_clusters)) {

      for (jj in seq_along(x_npc)) {

        grid.text(
          label =
            profile_condition_labels[jj],
          x = unit(
            x_npc[jj],
            "npc"
          ),
          y = unit(
            plot_y0 - 0.07,
            "npc"
          ),
          just = "top",
          rot = 45,
          gp = gpar(
            fontsize = 5.8
          )
        )
      }
    }

    popViewport()
  }

  ## one shared y-axis title
  grid.text(
    label = "Mean row Z-score",
    x = unit(
      0.035,
      "npc"
    ),
    y = unit(
      0.5,
      "npc"
    ),
    rot = 90,
    gp = gpar(
      fontsize = 7,
      fontface = "bold"
    )
  )

  ## one shared x-axis title
  grid.text(
    label = "Condition",
    x = unit(
      0.57,
      "npc"
    ),
    y = unit(
      0.01,
      "npc"
    ),
    gp = gpar(
      fontsize = 7,
      fontface = "bold"
    )
  )

  upViewport(2)
}



## ------------------------------------------------------------
## Write PDF
## ------------------------------------------------------------

pdf(
  file.path(
    outdir,
    "Figure7_02_ERG_rescue_factorial_DEG_heatmap.pdf"
  ),
  width = 9.2,
  height = 8.0,
  useDingbats = FALSE
)

draw(
  final_ht,

  heatmap_legend_side = "right",
  annotation_legend_side = "right",

  merge_legends = TRUE
)

draw_profile_stack()

dev.off()

## PNG
png(
  file.path(
    outdir,
    "Figure7_02_ERG_rescue_factorial_DEG_heatmap.png"
  ),
  width = 3200,
  height = 2800,
  res = 300,
  bg = "white"
)

draw(
  final_ht,

  heatmap_legend_side = "right",
  annotation_legend_side = "right",

  merge_legends = TRUE
)

draw_profile_stack()

dev.off()

## ------------------------------------------------------------
## Source data
## ------------------------------------------------------------

fwrite(
  deg_long,
  file.path(
    outdir,
    "Figure7_02_ERG_rescue_factorial_DEG_union.tsv"
  ),
  sep = "\t"
)

fwrite(
  data.table(
    gene_name = rownames(mat_z),
    module = as.character(row_module),
    mat_z
  ),
  file.path(
    outdir,
    "Figure7_02_ERG_rescue_factorial_heatmap_matrix.tsv.gz"
  ),
  sep = "\t"
)

cluster_source <- data.table(
  gene_name = rownames(condition_mean_mat),
  cluster = as.character(cluster_label),
  condition_mean_mat
)

fwrite(
  cluster_source,
  file.path(
    outdir,
    "Figure7_02_ERG_rescue_factorial_gene_clusters.tsv.gz"
  ),
  sep = "\t"
)

cluster_profile_source <- data.table(
  cluster = cluster_label,
  condition_mean_z
)[
  ,
  lapply(
    .SD,
    mean,
    na.rm = TRUE
  ),
  by = cluster
]

fwrite(
  cluster_profile_source,
  file.path(
    outdir,
    "Figure7_02_ERG_rescue_factorial_cluster_profiles.tsv"
  ),
  sep = "\t"
)

cat("\n02 factorial DEG heatmap complete.\n")
cat(
  "Genes plotted:",
  nrow(mat_z),
  "\n"
)

cat(
  "IK1-down + ERG CRISPRi-down genes in heatmap:",
  sum(row_module ==
        "IK1-down + ERG CRISPRi-down"),
  "\n"
)

## CLEAN MAIN-FIGURE VERSION
## Six condition means rather than 18 replicate columns

cat("\n===== BUILDING CLEAN SIX-CONDITION HEATMAP =====\n")

## condition_mean_z is already:
##
## Control
## OHT low
## OHT high
## DOX
## DOX + OHT low
## DOX + OHT high
##
## and rows have already been ordered by the mechanistic
## condition-mean clustering.

main_mat <- condition_mean_z

## Clamp for display
main_mat[
  main_mat > 2.5
] <- 2.5

main_mat[
  main_mat < -2.5
] <- -2.5

## ------------------------------------------------------------
## Clean experimental labels
## ------------------------------------------------------------

main_labels <- c(
  "Control",
  "OHT\nlow",
  "OHT\nhigh",
  "DOX",
  "DOX +\nOHT low",
  "DOX +\nOHT high"
)

colnames(main_mat) <- main_labels

## ------------------------------------------------------------
## Top factorial annotations
## ------------------------------------------------------------

main_DOX <- factor(
  c(
    "no",
    "no",
    "no",
    "yes",
    "yes",
    "yes"
  ),
  levels = c(
    "no",
    "yes"
  )
)

main_OHT <- factor(
  c(
    "none",
    "low",
    "high",
    "none",
    "low",
    "high"
  ),
  levels = c(
    "none",
    "low",
    "high"
  )
)

main_top_ha <- HeatmapAnnotation(

  DOX = main_DOX,

  `OHT dose` = main_OHT,

  col = list(

    DOX = c(
      "no" = "grey80",
      "yes" = "grey25"
    ),

    `OHT dose` = c(
      "none" = "white",
      "low" = "grey65",
      "high" = "grey25"
    )
  ),

  annotation_name_gp = gpar(
    fontsize = 8,
    fontface = "bold"
  ),

  simple_anno_size = unit(
    4,
    "mm"
  )
)

## ------------------------------------------------------------
## Module annotation
## use same reordered row_module as replicate heatmap
## ------------------------------------------------------------

main_left_ha <- rowAnnotation(

  Module = row_module,

  col = list(
    Module = c(
      "IK1-down + ERG CRISPRi-down" =
        "#3C78D8",

      "Other rescue DEG" =
        "grey80"
    )
  ),

  show_annotation_name = FALSE,

  width = unit(
    3,
    "mm"
  )
)

## ------------------------------------------------------------
## Selected gene labels
## ------------------------------------------------------------

main_label_genes <- c(
  "ERG",
  "ITGA6",
  "CD34",
  "IL6R",
  "NRP1",
  "INPP4B",
  "PLVAP",
  "SLCO2B1"
)

main_label_genes <- intersect(
  main_label_genes,
  rownames(main_mat)
)

main_mark_ha <- rowAnnotation(

  mark = anno_mark(

    at = which(
      rownames(main_mat) %in%
        main_label_genes
    ),

    labels = rownames(main_mat)[
      which(
        rownames(main_mat) %in%
          main_label_genes
      )
    ],

    labels_gp = gpar(
      fontsize = 8
    ),

    link_width = unit(
      3,
      "mm"
    ),

    padding = unit(
      1,
      "mm"
    )
  ),

  width = unit(
    20,
    "mm"
  )
)

## ------------------------------------------------------------
## Six-condition main heatmap
##
## Rows remain split into C1-C5, but columns are NOT split.
## This is deliberately compact and mechanistic.
## ------------------------------------------------------------

ht_main <- Heatmap(

  main_mat,

  name = "Expression",

  col = expr_col,

  top_annotation =
    main_top_ha,

  left_annotation =
    main_left_ha,

  cluster_columns = FALSE,

  cluster_rows = FALSE,

  row_split =
    cluster_label,

  row_gap = unit(
    1.2,
    "mm"
  ),

  column_gap = unit(
    0,
    "mm"
  ),

  show_column_dend = FALSE,

  show_row_dend = FALSE,

  show_column_names = TRUE,

  column_names_rot = 35,

  column_names_gp = gpar(
    fontsize = 8
  ),

  show_row_names = FALSE,

  row_title_gp = gpar(
    fontsize = 7,
    fontface = "bold"
  ),

  column_title =
    "ERG induction/rescue RNA-seq",

  column_title_gp = gpar(
    fontsize = 12,
    fontface = "bold"
  ),

  use_raster = TRUE,

  raster_quality = 3,

  heatmap_legend_param = list(
    title = "Mean\nrow Z-score",
    at = c(
      -2,
      0,
      2
    )
  )
)

## ------------------------------------------------------------
## Main-figure cluster profiles
##
## Profiles are aligned with C1-C5 and inherit the relative
## height of each heatmap row cluster, matching the style used
## elsewhere in the manuscript.
##
## Each profile = mean row Z-score across genes in that cluster
## for the six condition means shown in the heatmap.
## ------------------------------------------------------------

main_profile_ylim <- c(
  -2.25,
  2.25
)

main_profile_labels <- c(
  "Ctrl",
  "OHT-L",
  "OHT-H",
  "DOX",
  "D+L",
  "D+H"
)

## ------------------------------------------------------------
## Stable proportional side-profile column
##
## Reserve one empty annotation column, then draw C1-C5
## manually after ComplexHeatmap renders the heatmap.
##
## This avoids anno_block() / row-split indexing problems.
## ------------------------------------------------------------

main_profile_clusters <- levels(cluster_label)

main_profile_labels <- c(
  "Ctrl",
  "OHT-L",
  "OHT-H",
  "DOX",
  "D+L",
  "D+H"
)

main_profile_ylim <- c(
  -2.25,
  2.25
)

## One six-condition mean profile per cluster
main_profile_matrix <- vapply(
  main_profile_clusters,
  function(cl) {

    ii <- which(
      cluster_label == cl
    )

    colMeans(
      main_mat[
        ii,
        ,
        drop = FALSE
      ],
      na.rm = TRUE
    )
  },
  numeric(6)
)

main_profile_matrix <- t(
  main_profile_matrix
)

rownames(main_profile_matrix) <-
  main_profile_clusters

colnames(main_profile_matrix) <-
  main_profile_labels

## Cluster sizes determine relative profile-panel heights
main_profile_n <- table(
  factor(
    cluster_label,
    levels = main_profile_clusters
  )
)

main_profile_clusters <- levels(cluster_label)

main_profile_labels <- c(
  "Ctrl",
  "OHT-L",
  "OHT-H",
  "DOX",
  "D+L",
  "D+H"
)

main_profile_ylim <- c(
  -2.25,
  2.25
)

## ------------------------------------------------------------
## Calculate one six-condition mean profile per cluster
## ------------------------------------------------------------

main_profile_matrix <- vapply(
  main_profile_clusters,
  function(cl) {

    ii <- which(
      cluster_label == cl
    )

    colMeans(
      main_mat[
        ii,
        ,
        drop = FALSE
      ],
      na.rm = TRUE
    )
  },
  numeric(6)
)

main_profile_matrix <- t(
  main_profile_matrix
)

rownames(main_profile_matrix) <-
  main_profile_clusters

colnames(main_profile_matrix) <-
  main_profile_labels

## ------------------------------------------------------------
## Reserve a single fixed-width blank column
##
## Profiles are drawn manually into five EQUAL rows.
## They do NOT inherit heatmap cluster heights.
## ------------------------------------------------------------

main_profile_ha <- rowAnnotation(

  Profile = anno_empty(
    width = unit(
      58,
      "mm"
    ),
    border = FALSE
  ),

  show_annotation_name = FALSE
)

main_final_ht <-
  ht_main +
  main_mark_ha +
  main_profile_ha

## ------------------------------------------------------------
## Equal-size 1-column x 5-row profile stack
## ------------------------------------------------------------

draw_main_profile_stack <- function() {

  seekViewport(
    "annotation_Profile_1"
  )

  ## One large viewport containing a 5 x 1 grid.
  pushViewport(
    viewport(
      x = unit(
        0.5,
        "npc"
      ),
      y = unit(
        0.5,
        "npc"
      ),
      width = unit(
        1,
        "npc"
      ),
      height = unit(
        1,
        "npc"
      ),

      layout = grid.layout(
        nrow = 5,
        ncol = 1,

        ## EXACTLY equal heights
        heights = unit(
          rep(
            1,
            5
          ),
          "null"
        )
      )
    )
  )

  for (
    ii in seq_along(
      main_profile_clusters
    )
  ) {

    cl <- main_profile_clusters[ii]

    pushViewport(
      viewport(
        layout.pos.row = ii,
        layout.pos.col = 1
      )
    )

    prof <- main_profile_matrix[
      cl,
      ,
      drop = TRUE
    ]

    prof <- pmax(
      main_profile_ylim[1],
      pmin(
        main_profile_ylim[2],
        prof
      )
    )

    ## --------------------------------------------------------
    ## Identical plot geometry for all five panels
    ## --------------------------------------------------------

    plot_x0 <- 0.20
    plot_x1 <- 0.95

    plot_y0 <- 0.22
    plot_y1 <- 0.85

    x_npc <- seq(
      plot_x0,
      plot_x1,
      length.out = 6
    )

    z_to_npc <- function(z) {

      plot_y0 +
        (
          (
            z -
            main_profile_ylim[1]
          ) /
          diff(
            main_profile_ylim
          )
        ) *
        (
          plot_y1 -
          plot_y0
        )
    }

    y_npc <- vapply(
      prof,
      z_to_npc,
      numeric(1)
    )

    ## --------------------------------------------------------
    ## Axes
    ## --------------------------------------------------------

    grid.lines(
      x = unit(
        c(
          plot_x0,
          plot_x0
        ),
        "npc"
      ),
      y = unit(
        c(
          plot_y0,
          plot_y1
        ),
        "npc"
      ),
      gp = gpar(
        col = "black",
        lwd = 0.7
      )
    )

    grid.lines(
      x = unit(
        c(
          plot_x0,
          plot_x1
        ),
        "npc"
      ),
      y = unit(
        c(
          plot_y0,
          plot_y0
        ),
        "npc"
      ),
      gp = gpar(
        col = "black",
        lwd = 0.7
      )
    )

    ## --------------------------------------------------------
    ## Common y ticks: -2, 0, 2
    ## --------------------------------------------------------

    for (
      zz in c(
        -2,
        0,
        2
      )
    ) {

      yy <- z_to_npc(
        zz
      )

      grid.lines(
        x = unit(
          c(
            plot_x0 - 0.015,
            plot_x0
          ),
          "npc"
        ),
        y = unit(
          c(
            yy,
            yy
          ),
          "npc"
        ),
        gp = gpar(
          col = "black",
          lwd = 0.55
        )
      )

      grid.text(
        label = as.character(
          zz
        ),
        x = unit(
          plot_x0 - 0.028,
          "npc"
        ),
        y = unit(
          yy,
          "npc"
        ),
        just = "right",
        gp = gpar(
          fontsize = 5.8
        )
      )
    }

    ## zero reference
    zero_y <- z_to_npc(
      0
    )

    grid.lines(
      x = unit(
        c(
          plot_x0,
          plot_x1
        ),
        "npc"
      ),
      y = unit(
        c(
          zero_y,
          zero_y
        ),
        "npc"
      ),
      gp = gpar(
        col = "grey75",
        lwd = 0.55,
        lty = 2
      )
    )

    ## --------------------------------------------------------
    ## Divider between no-DOX and DOX halves
    ## --------------------------------------------------------

    boundary_x <- mean(
      x_npc[
        c(
          3,
          4
        )
      ]
    )

    grid.lines(
      x = unit(
        c(
          boundary_x,
          boundary_x
        ),
        "npc"
      ),
      y = unit(
        c(
          plot_y0,
          plot_y1
        ),
        "npc"
      ),
      gp = gpar(
        col = "grey80",
        lwd = 0.55,
        lty = 3
      )
    )

    ## --------------------------------------------------------
    ## Profile line
    ## --------------------------------------------------------

    grid.lines(
      x = unit(
        x_npc,
        "npc"
      ),
      y = unit(
        y_npc,
        "npc"
      ),
      gp = gpar(
        col = "black",
        lwd = 1.25
      )
    )

    ## Experimental-state colors
    point_fill <- c(
      "#BDBDBD", # Control
      "#B79AC8", # OHT low
      "#B79AC8", # OHT high
      "#8064A2", # DOX
      "#5B3C88", # DOX + OHT low
      "#5B3C88"  # DOX + OHT high
    )

    grid.points(
      x = unit(
        x_npc,
        "npc"
      ),
      y = unit(
        y_npc,
        "npc"
      ),
      pch = 21,
      size = unit(
        2.0,
        "mm"
      ),
      gp = gpar(
        col = "black",
        fill = point_fill,
        lwd = 0.6
      )
    )

    ## --------------------------------------------------------
    ## Cluster label
    ## --------------------------------------------------------

    grid.text(
      label = cl,
      x = unit(
        plot_x0,
        "npc"
      ),
      y = unit(
        0.94,
        "npc"
      ),
      just = c(
        "left",
        "top"
      ),
      gp = gpar(
        fontsize = 6.7,
        fontface = "bold"
      )
    )

    ## --------------------------------------------------------
    ## X ticks on every panel
    ## --------------------------------------------------------

    for (
      xx in x_npc
    ) {

      grid.lines(
        x = unit(
          c(
            xx,
            xx
          ),
          "npc"
        ),
        y = unit(
          c(
            plot_y0,
            plot_y0 - 0.015
          ),
          "npc"
        ),
        gp = gpar(
          col = "black",
          lwd = 0.45
        )
      )
    }

    ## --------------------------------------------------------
    ## X labels ONLY on bottom plot
    ## --------------------------------------------------------

    if (
      ii ==
      length(
        main_profile_clusters
      )
    ) {

      for (
        jj in seq_along(
          x_npc
        )
      ) {

        grid.text(
          label =
            main_profile_labels[jj],

          x = unit(
            x_npc[jj],
            "npc"
          ),

          y = unit(
            plot_y0 - 0.06,
            "npc"
          ),

          just = "top",

          rot = 45,

          gp = gpar(
            fontsize = 5.5
          )
        )
      }
    }

    popViewport()
  }

  ## ----------------------------------------------------------
  ## ONE shared y-axis label
  ## ----------------------------------------------------------

  grid.text(
    label =
      "Mean row Z-score",

    x = unit(
      0.035,
      "npc"
    ),

    y = unit(
      0.50,
      "npc"
    ),

    rot = 90,

    gp = gpar(
      fontsize = 7,
      fontface = "bold"
    )
  )

  ## ----------------------------------------------------------
  ## ONE shared x-axis label
  ## ----------------------------------------------------------

  grid.text(
    label =
      "Condition",

    x = unit(
      0.58,
      "npc"
    ),

    y = unit(
      0.008,
      "npc"
    ),

    gp = gpar(
      fontsize = 7,
      fontface = "bold"
    )
  )

  upViewport(
    2
  )
}

## ------------------------------------------------------------
## Save clean main version
## ------------------------------------------------------------

pdf(
  file.path(
    outdir,
    "Figure7_02b_ERG_rescue_condition_mean_heatmap.pdf"
  ),
  width = 6.4,
  height = 9.2,
  useDingbats = FALSE
)

draw(
  main_final_ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legends = TRUE
)

draw_main_profile_stack()

dev.off()

png(
  file.path(
    outdir,
    "Figure7_02b_ERG_rescue_condition_mean_heatmap.png"
  ),
  width = 2100,
  height = 3000,
  res = 300,
  bg = "white"
)

draw(
  main_final_ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legends = TRUE
)

draw_main_profile_stack()

dev.off()

fwrite(
  data.table(
    gene_name = rownames(main_mat),
    cluster = as.character(cluster_label),
    module = as.character(row_module),
    main_mat
  ),
  file.path(
    outdir,
    "Figure7_02b_ERG_rescue_condition_mean_heatmap_matrix.tsv.gz"
  ),
  sep = "\t"
)

cat(
  "\n02b clean six-condition heatmap complete.\n"
)
