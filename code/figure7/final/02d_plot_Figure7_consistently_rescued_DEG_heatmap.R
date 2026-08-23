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

dox_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_DOX_vs_control.tsv.gz"
)

low_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_DOX_OHT_low_vs_DOX.tsv.gz"
)

high_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_DOX_OHT_high_vs_DOX.tsv.gz"
)

integration_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_IK1_ERG_CRISPRi_ERG_rescue_integration.tsv.gz"
)

stopifnot(
  file.exists(counts_file),
  file.exists(meta_file),
  file.exists(dox_file),
  file.exists(low_file),
  file.exists(high_file),
  file.exists(integration_file)
)

counts <- fread(counts_file)
meta <- fread(meta_file)
dox <- fread(dox_file)
low <- fread(low_file)
high <- fread(high_file)
integration <- fread(integration_file)

## ------------------------------------------------------------
## Collapse duplicate gene symbols before cross-contrast merge
##
## Some DESeq2 source tables contain more than one row mapping
## to the same gene_name. A direct merge therefore produces a
## cartesian expansion.
##
## Retain one representative row per gene symbol:
##   1. smallest adjusted P value
##   2. largest absolute log2FC as tie-breaker
## ------------------------------------------------------------

collapse_gene_symbol <- function(dt, label) {

  dt <- copy(dt)

  dt <- dt[
    !is.na(gene_name) &
      gene_name != ""
  ]

  dup_n <- dt[
    duplicated(gene_name) |
      duplicated(gene_name, fromLast = TRUE),
    uniqueN(gene_name)
  ]

  cat(
    label,
    ": rows =", nrow(dt),
    " unique genes =", uniqueN(dt$gene_name),
    " duplicated gene symbols =", dup_n,
    "\n"
  )

  dt[
    ,
    abs_lfc_for_order :=
      abs(log2FoldChange)
  ]

  ## NA padj values sort last.
  setorderv(
    dt,
    cols = c(
      "gene_name",
      "padj",
      "abs_lfc_for_order"
    ),
    order = c(
      1L,
      1L,
      -1L
    ),
    na.last = TRUE
  )

  dt <- unique(
    dt,
    by = "gene_name"
  )

  dt[
    ,
    abs_lfc_for_order := NULL
  ]

  dt
}

dox <- collapse_gene_symbol(
  dox,
  "DOX vs control"
)

low <- collapse_gene_symbol(
  low,
  "DOX+OHT low vs DOX"
)

high <- collapse_gene_symbol(
  high,
  "DOX+OHT high vs DOX"
)

stopifnot(
  !anyDuplicated(dox$gene_name),
  !anyDuplicated(low$gene_name),
  !anyDuplicated(high$gene_name)
)

## ------------------------------------------------------------
## Standardize relevant columns
## ------------------------------------------------------------

dox <- dox[
  ,
  .(
    gene_name,
    DOX_log2FC = log2FoldChange,
    DOX_padj = padj
  )
]

low <- low[
  ,
  .(
    gene_name,
    rescue_low_log2FC = log2FoldChange,
    rescue_low_padj = padj
  )
]

high <- high[
  ,
  .(
    gene_name,
    rescue_high_log2FC = log2FoldChange,
    rescue_high_padj = padj
  )
]

z <- Reduce(
  function(a, b) {
    merge(
      a,
      b,
      by = "gene_name",
      all = FALSE
    )
  },
  list(
    dox,
    low,
    high
  )
)

## ------------------------------------------------------------
## Define consistent rescue
##
## DOX-responsive:
##   FDR < 0.05
##   |log2FC| > 1
##
## Rescue:
##   low and high both FDR < 0.05
##   low and high both opposite direction to DOX
## ------------------------------------------------------------

z[
  ,
  DOX_DEG :=
    !is.na(DOX_padj) &
    DOX_padj < 0.05 &
    abs(DOX_log2FC) > 1
]

z[
  ,
  low_significant :=
    !is.na(rescue_low_padj) &
    rescue_low_padj < 0.05
]

z[
  ,
  high_significant :=
    !is.na(rescue_high_padj) &
    rescue_high_padj < 0.05
]

z[
  ,
  low_reversed :=
    sign(rescue_low_log2FC) ==
    -sign(DOX_log2FC)
]

z[
  ,
  high_reversed :=
    sign(rescue_high_log2FC) ==
    -sign(DOX_log2FC)
]

z[
  ,
  consistently_rescued :=
    DOX_DEG &
    low_significant &
    high_significant &
    low_reversed &
    high_reversed
]

rescued <- z[
  consistently_rescued == TRUE
]

cat("\n===== CONSISTENTLY RESCUED DOX DEGs =====\n")
cat("N =", nrow(rescued), "\n")

cat("\nDOX direction:\n")
print(
  rescued[
    ,
    .N,
    by = .(
      DOX_direction = fifelse(
        DOX_log2FC > 0,
        "DOX-up",
        "DOX-down"
      )
    )
  ]
)

## ------------------------------------------------------------
## Build six-condition mean matrix
## ------------------------------------------------------------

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
  "OHT\nlow",
  "OHT\nhigh",
  "DOX",
  "DOX +\nOHT low",
  "DOX +\nOHT high"
)

d <- counts[
  gene_name %chin% rescued$gene_name
]

stopifnot(
  all(
    rescued$gene_name %in%
      d$gene_name
  )
)

mat <- matrix(
  NA_real_,
  nrow = nrow(d),
  ncol = 6
)

rownames(mat) <- d$gene_name
colnames(mat) <- condition_labels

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

  m <- as.matrix(
    d[
      ,
      ..samples
    ]
  )

  storage.mode(m) <- "numeric"

  mat[, jj] <- rowMeans(
    log2(m + 1),
    na.rm = TRUE
  )
}

## ------------------------------------------------------------
## Row Z-score
## ------------------------------------------------------------

mat_z <- t(
  scale(
    t(mat)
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

## ------------------------------------------------------------
## Separate DOX-up and DOX-down genes, then cluster within each
## ------------------------------------------------------------

rescued_lookup <- rescued[
  match(
    rownames(mat_z),
    gene_name
  )
]

direction <- factor(
  fifelse(
    rescued_lookup$DOX_log2FC > 0,
    "DOX-up / rescued down",
    "DOX-down / rescued up"
  ),
  levels = c(
    "DOX-up / rescued down",
    "DOX-down / rescued up"
  )
)

## Cluster on the six-condition profiles
hc <- hclust(
  dist(mat_z),
  method = "ward.D2"
)

ord <- hc$order

mat_z <- mat_z[
  ord,
  ,
  drop = FALSE
]

direction <- direction[
  ord
]

rescued_lookup <- rescued_lookup[
  ord
]

## ------------------------------------------------------------
## Concordant IK1/ERG module annotation
## ------------------------------------------------------------

module_genes <- integration[
  IK1_class == "Down" &
    ERG_class == "Down",
  unique(gene_name)
]

module <- factor(
  ifelse(
    rownames(mat_z) %in% module_genes,
    "Concordant IK1/ERG-down",
    "Other consistently rescued DEG"
  ),
  levels = c(
    "Concordant IK1/ERG-down",
    "Other consistently rescued DEG"
  )
)

left_ha <- rowAnnotation(
  Module = module,

  col = list(
    Module = c(
      "Concordant IK1/ERG-down" =
        "#3C78D8",

      "Other consistently rescued DEG" =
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
## Experimental annotations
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

## ------------------------------------------------------------
## Heatmap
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
    "#EF6A5B"
  )
)

ht <- Heatmap(
  mat_z,

  name = "Mean\nrow Z-score",

  col = expr_col,

  top_annotation = top_ha,

  left_annotation = left_ha,

  row_split = direction,

  row_gap = unit(
    2,
    "mm"
  ),

  cluster_rows = FALSE,

  cluster_columns = FALSE,

  show_row_dend = FALSE,

  show_column_dend = FALSE,

  show_row_names = TRUE,

  row_names_gp = gpar(
    fontsize = 6.5
  ),

  row_names_side = "right",

  show_column_names = TRUE,

  column_names_rot = 35,

  column_names_gp = gpar(
    fontsize = 8
  ),

  row_title_gp = gpar(
    fontsize = 9,
    fontface = "bold"
  ),

  column_title =
    "Consistently rescued DOX-responsive genes",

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

ht_final <- ht

pdf(
  file.path(
    outdir,
    "Figure7_02d_consistently_rescued_DEG_heatmap.pdf"
  ),
  width = 5.2,
  height = 7.0,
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
    "Figure7_02d_consistently_rescued_DEG_heatmap.png"
  ),
  width = 1800,
  height = 2400,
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

## ------------------------------------------------------------
## Source data
## ------------------------------------------------------------

fwrite(
  rescued,
  file.path(
    outdir,
    "Figure7_02d_consistently_rescued_DEGs.tsv"
  ),
  sep = "\t"
)

fwrite(
  data.table(
    gene_name = rownames(mat_z),
    direction = as.character(direction),
    module = as.character(module),
    mat_z
  ),
  file.path(
    outdir,
    "Figure7_02d_consistently_rescued_DEG_heatmap_matrix.tsv.gz"
  ),
  sep = "\t"
)

cat("\n02d consistently rescued DEG heatmap complete.\n")
