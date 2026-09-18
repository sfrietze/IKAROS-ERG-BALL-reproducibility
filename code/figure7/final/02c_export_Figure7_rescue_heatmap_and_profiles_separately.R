#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(ggplot2)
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

cluster_file <- paste0(
  outdir,
  "/Figure7_02_ERG_rescue_factorial_gene_clusters.tsv.gz"
)

stopifnot(
  file.exists(counts_file),
  file.exists(meta_file),
  file.exists(integration_file),
  file.exists(cluster_file)
)

counts <- fread(counts_file)
meta <- fread(meta_file)
integration <- fread(integration_file)
clusters <- fread(cluster_file)

stopifnot(
  all(c("gene_name", "cluster") %in% names(clusters))
)

## Experimental ordering

condition_levels <- c(
  "control",
  "OHT_low",
  "OHT_high",
  "DOX",
  "DOX_OHT_low",
  "DOX_OHT_high"
)

condition_labels <- c(
  "Control",
  "OHT low",
  "OHT high",
  "DOX",
  "DOX + OHT low",
  "DOX + OHT high"
)

short_labels <- c(
  "Ctrl",
  "OHT-L",
  "OHT-H",
  "DOX",
  "D+L",
  "D+H"
)

## Build six-condition mean expression matrix

genes <- clusters$gene_name

d <- counts[
  gene_name %chin% genes
]

stopifnot(
  all(genes %in% d$gene_name)
)

## preserve existing cluster/row ordering
d <- d[
  match(
    genes,
    gene_name
  )
]

stopifnot(
  identical(
    d$gene_name,
    genes
  )
)

mat_mean <- matrix(
  NA_real_,
  nrow = nrow(d),
  ncol = length(condition_levels)
)

rownames(mat_mean) <- d$gene_name
colnames(mat_mean) <- condition_labels

for (jj in seq_along(condition_levels)) {

  cond <- condition_levels[jj]

  samples <- meta[
    condition == cond,
    sample_id
  ]

  stopifnot(
    length(samples) == 3L,
    all(samples %in% names(d))
  )

  z <- as.matrix(
    d[
      ,
      ..samples
    ]
  )

  storage.mode(z) <- "numeric"

  ## mean of log2 normalized counts
  mat_mean[, jj] <- rowMeans(
    log2(z + 1),
    na.rm = TRUE
  )
}

## Row Z-score

mat_z <- t(
  scale(
    t(mat_mean)
  )
)

mat_z[
  !is.finite(mat_z)
] <- 0

mat_z[
  mat_z > 2.5
] <- 2.5

mat_z[
  mat_z < -2.5
] <- -2.5

cluster_factor <- factor(
  clusters$cluster,
  levels = c(
    "C1",
    "C2",
    "C3",
    "C4",
    "C5"
  )
)

## Module annotation

erg_module <- integration[
  IK1_class == "Down" &
    ERG_class == "Down",
  unique(gene_name)
]

module_class <- ifelse(
  rownames(mat_z) %in% erg_module,
  "IK1-down + ERG CRISPRi-down",
  "Other rescue DEG"
)

module_class <- factor(
  module_class,
  levels = c(
    "IK1-down + ERG CRISPRi-down",
    "Other rescue DEG"
  )
)

## HEATMAP ONLY

expr_col <- colorRamp2(
  c(
    -2.5,
    0,
    2.5
  ),
  c(
    "#3C78D8",
    "white",
    "#EF6A5B"
  )
)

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

top_ha <- HeatmapAnnotation(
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

  simple_anno_size = unit(
    4,
    "mm"
  )
)

left_ha <- rowAnnotation(
  Module = module_class,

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
    20,
    "mm"
  )
)

ht <- Heatmap(
  mat_z,

  name = "Mean\nrow Z-score",

  col = expr_col,

  top_annotation = top_ha,

  left_annotation = left_ha,

  cluster_rows = FALSE,

  row_split = cluster_factor,

  row_gap = unit(
    1.2,
    "mm"
  ),

  cluster_columns = FALSE,

  column_gap = unit(
    0,
    "mm"
  ),

  show_row_dend = FALSE,

  show_column_dend = FALSE,

  show_row_names = FALSE,

  show_column_names = TRUE,

  column_names_rot = 35,

  column_names_gp = gpar(
    fontsize = 8
  ),

  row_title_gp = gpar(
    fontsize = 8,
    fontface = "bold"
  ),

  column_title =
    "ERG induction/rescue RNA-seq",

  column_title_gp = gpar(
    fontsize = 12,
    fontface = "bold"
  ),

  heatmap_legend_param = list(
    at = c(
      -2,
      0,
      2
    )
  )
)

ht_final <- ht + mark_ha

pdf(
  file.path(
    outdir,
    "Figure7_02b_rescue_condition_mean_heatmap_ONLY.pdf"
  ),
  width = 5.0,
  height = 7.5,
  useDingbats = FALSE
)

draw(
  ht_final,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legends = TRUE
)

dev.off()

png(
  file.path(
    outdir,
    "Figure7_02b_rescue_condition_mean_heatmap_ONLY.png"
  ),
  width = 1800,
  height = 2600,
  res = 300,
  bg = "white"
)

draw(
  ht_final,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legends = TRUE
)

dev.off()

## SIDE PROFILE DATA

profile_dt <- as.data.table(
  mat_z,
  keep.rownames = "gene_name"
)

profile_dt[
  ,
  cluster := cluster_factor
]

profile_long <- melt(
  profile_dt,
  id.vars = c(
    "gene_name",
    "cluster"
  ),
  variable.name = "condition",
  value.name = "row_z"
)

profile_long[
  ,
  condition := factor(
    condition,
    levels = condition_labels,
    labels = short_labels
  )
]

profile_summary <- profile_long[
  ,
  .(
    mean_row_z =
      mean(
        row_z,
        na.rm = TRUE
      )
  ),
  by = .(
    cluster,
    condition
  )
]

profile_summary[
  ,
  state := fifelse(
    condition == "Ctrl",
    "Control",
    fifelse(
      condition %chin% c(
        "OHT-L",
        "OHT-H"
      ),
      "OHT",
      fifelse(
        condition == "DOX",
        "DOX",
        "DOX + OHT"
      )
    )
  )
]

profile_summary[
  ,
  state := factor(
    state,
    levels = c(
      "Control",
      "OHT",
      "DOX",
      "DOX + OHT"
    )
  )
]

profile_summary[
  ,
  arm := fifelse(
    condition %chin% c(
      "Ctrl",
      "OHT-L",
      "OHT-H"
    ),
    "no_DOX",
    "DOX"
  )
]

cat("\n===== CLUSTER PROFILE SUMMARY =====\n")
print(profile_summary)

## SIDE PROFILE PLOT ONLY
##
## Normal ggplot facets:
## 1 column x 5 equal-height rows

state_cols <- c(
  "Control" = "#BDBDBD",
  "OHT" = "#B79AC8",
  "DOX" = "#8064A2",
  "DOX + OHT" = "#5B3C88"
)

p_profile <- ggplot(
  profile_summary,
  aes(
    x = condition,
    y = mean_row_z,
    group = arm
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4,
    colour = "grey70"
  ) +

  geom_vline(
    xintercept = 3.5,
    linetype = "dotted",
    linewidth = 0.4,
    colour = "grey75"
  ) +


  geom_line(
    linewidth = 0.65,
    colour = "black"
  ) +

  geom_point(
    aes(
      fill = state
    ),
    shape = 21,
    size = 2.4,
    stroke = 0.55,
    colour = "black"
  ) +

  facet_grid(
    cluster ~ .
  ) +

  scale_fill_manual(
    values = state_cols,
    drop = FALSE
  ) +

  scale_y_continuous(
    limits = c(
      -2.25,
      2.25
    ),
    breaks = c(
      -2,
      0,
      2
    ),
    expand = expansion(
      mult = c(
        0.04,
        0.08
      )
    )
  ) +

  labs(
    x = "Condition",
    y = "Mean row Z-score",
    fill = NULL
  ) +

  theme_classic(
    base_size = 10
  ) +

  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.6
    ),

    axis.line = element_blank(),

    axis.text = element_text(
      colour = "black"
    ),

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 8
    ),

    axis.title = element_text(
      colour = "black"
    ),

    strip.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.6
    ),

    strip.text.y = element_text(
      face = "bold",
      angle = 0,
      size = 9
    ),

    legend.position = "bottom",

    legend.key.size = unit(
      3.5,
      "mm"
    ),

    panel.spacing.y = unit(
      2.5,
      "mm"
    ),

    plot.margin = margin(
      5,
      5,
      5,
      5
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7_02c_rescue_cluster_profiles_ONLY.pdf"
  ),
  p_profile,
  width = 1.65,
  height = 7.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_02c_rescue_cluster_profiles_ONLY.png"
  ),
  p_profile,
  width = 1.65,
  height = 7.5,
  dpi = 400,
  bg = "white"
)

## Source data

fwrite(
  data.table(
    gene_name = rownames(mat_z),
    cluster = as.character(cluster_factor),
    module = as.character(module_class),
    mat_z
  ),
  file.path(
    outdir,
    "Figure7_02b_rescue_condition_mean_heatmap_source.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  profile_summary,
  file.path(
    outdir,
    "Figure7_02c_rescue_cluster_profiles_source.tsv"
  ),
  sep = "\t"
)

cat("\nSeparate Figure 7 rescue panels complete.\n")

cat(
  "Heatmap: ",
  file.path(
    outdir,
    "Figure7_02b_rescue_condition_mean_heatmap_ONLY.pdf"
  ),
  "\n",
  sep = ""
)

cat(
  "Profiles: ",
  file.path(
    outdir,
    "Figure7_02c_rescue_cluster_profiles_ONLY.pdf"
  ),
  "\n",
  sep = ""
)
