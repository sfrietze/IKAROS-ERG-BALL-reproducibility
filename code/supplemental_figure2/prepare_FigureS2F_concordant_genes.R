suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

healthy_counts_file <- "data/figure2/healthy_bcell/preB_healthy_counts.csv"
healthy_meta_file <- "data/figure2/healthy_bcell/BDev_meta.csv"

ik_counts_file <- "data/rna/raw_counts.tsv"
ik_meta_file <- "data/rna/sample_metadata.tsv"

out_dir <- "output/supplemental_tables"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

healthy_counts <- fread(healthy_counts_file)

if (!"Gene" %in% names(healthy_counts)) {
  setnames(healthy_counts, 1, "Gene")
}

healthy_meta <- fread(
  healthy_meta_file,
  skip = 1,
  header = FALSE,
  col.names = c("sample", "category", "replicate")
)

healthy_meta[
  ,
  category := factor(
    category,
    levels = c("proB", "preBI", "preBIIL", "preBIIS")
  )
]

healthy_meta[
  ,
  replicate := factor(replicate)
]

healthy_samples <- healthy_meta$sample

if (!all(healthy_samples %in% names(healthy_counts))) {
  stop("Healthy metadata samples are missing from healthy count matrix.")
}

healthy_mat <- as.matrix(
  healthy_counts[, ..healthy_samples]
)

rownames(healthy_mat) <- healthy_counts$Gene

dds_h <- DESeqDataSetFromMatrix(
  countData = round(healthy_mat),
  colData = as.data.frame(healthy_meta),
  design = ~ replicate + category
)

keep_h <- rowSums(counts(dds_h)) >= 10
dds_h <- dds_h[keep_h, ]

dds_h <- DESeq(dds_h)

res_h <- results(
  dds_h,
  contrast = c("category", "preBIIL", "proB")
)

healthy_all <- as.data.table(
  as.data.frame(res_h),
  keep.rownames = "Gene"
)

healthy_degs <- healthy_all[
  !is.na(padj) &
  padj < 0.01 &
  abs(log2FoldChange) > 1
]

setorder(healthy_degs, padj)

fwrite(
  healthy_all,
  file.path(
    out_dir,
    "FigureS2F_healthy_preBIIL_vs_proB_DESeq2.tsv"
  ),
  sep = "\t"
)

fwrite(
  healthy_degs,
  file.path(
    out_dir,
    "FigureS2F_healthy_developmental_DEGs.tsv"
  ),
  sep = "\t"
)

ik_counts <- fread(ik_counts_file)
ik_meta <- fread(ik_meta_file)

ik_samples <- ik_meta$sample

if (!all(ik_samples %in% names(ik_counts))) {
  stop("IK1 metadata samples are missing from IK1 count matrix.")
}

ik_mat <- as.matrix(
  ik_counts[, ..ik_samples]
)

rownames(ik_mat) <- ik_counts$GeneID

run_ik <- function(cell_line) {
  target_cell_line <- cell_line
  meta_sub <- ik_meta[cell_line == target_cell_line]

  mat_sub <- ik_mat[
    ,
    meta_sub$sample,
    drop = FALSE
  ]

  dds <- DESeqDataSetFromMatrix(
    countData = round(mat_sub),
    colData = as.data.frame(meta_sub),
    design = ~ condition
  )

  keep <- rowSums(counts(dds)) >= 10
  dds <- dds[keep, ]

  dds <- DESeq(dds)

  res <- results(
    dds,
    contrast = c("condition", "IK1", "CON")
  )

  out <- as.data.table(
    as.data.frame(res),
    keep.rownames = "GeneID"
  )

  out
}

mxp5 <- run_ik("MXP5")
pdx2 <- run_ik("PDX2")

setnames(
  mxp5,
  c(
    "log2FoldChange",
    "pvalue",
    "padj"
  ),
  c(
    "MXP5_log2FC",
    "MXP5_pvalue",
    "MXP5_padj"
  )
)

setnames(
  pdx2,
  c(
    "log2FoldChange",
    "pvalue",
    "padj"
  ),
  c(
    "PDX2_log2FC",
    "PDX2_pvalue",
    "PDX2_padj"
  )
)

ik_joint <- merge(
  mxp5[
    ,
    .(
      GeneID,
      MXP5_log2FC,
      MXP5_pvalue,
      MXP5_padj
    )
  ],
  pdx2[
    ,
    .(
      GeneID,
      PDX2_log2FC,
      PDX2_pvalue,
      PDX2_padj
    )
  ],
  by = "GeneID",
  all = TRUE
)

ik_joint[
  ,
  IK1_concordant :=
    !is.na(MXP5_padj) &
    !is.na(PDX2_padj) &
    MXP5_padj < 0.05 &
    PDX2_padj < 0.05 &
    sign(MXP5_log2FC) == sign(PDX2_log2FC)
]

fwrite(
  ik_joint,
  file.path(
    out_dir,
    "FigureS2F_IK1_MXP5_PDX2_DEGs.tsv"
  ),
  sep = "\t"
)

fwrite(
  ik_joint[IK1_concordant == TRUE],
  file.path(
    out_dir,
    "FigureS2F_IK1_concordant_DEGs.tsv"
  ),
  sep = "\t"
)

gene_map <- fread(
  "data/rna/induction_normalized_counts.tsv.gz"
)[
  !is.na(Gene) & Gene != "",
  .(GeneID, Gene)
]

gene_map <- unique(gene_map, by = "GeneID")

ik_joint_symbol <- merge(
  ik_joint,
  gene_map,
  by = "GeneID",
  all.x = TRUE
)

stage_contrasts <- list(
  proB_to_preBI = c("category", "preBI", "proB"),
  preBI_to_preBIIS = c("category", "preBIIS", "preBI"),
  preBIIS_to_preBIIL = c("category", "preBIIL", "preBIIS"),
  proB_to_preBIIL = c("category", "preBIIL", "proB")
)

dev_transition_df <- rbindlist(
  lapply(
    names(stage_contrasts),
    function(transition_name) {
      res <- results(
        dds_h,
        contrast = stage_contrasts[[transition_name]]
      )

      out <- as.data.table(
        as.data.frame(res),
        keep.rownames = "Gene"
      )

      out[
        ,
        transition := transition_name
      ]

      out[
        ,
        .(
          Gene,
          transition,
          dev_log2FC = log2FoldChange,
          dev_pvalue = pvalue,
          dev_padj = padj
        )
      ]
    }
  )
)

healthy_transition_degs <- dev_transition_df[
  !is.na(dev_padj) &
  dev_padj < 0.01 &
  abs(dev_log2FC) > 1
]

fwrite(
  healthy_transition_degs,
  file.path(
    out_dir,
    "FigureS2F_healthy_developmental_transition_DEGs.tsv"
  ),
  sep = "\t"
)

mxp5_symbol <- merge(
  mxp5[
    ,
    .(
      GeneID,
      ik_log2FC = MXP5_log2FC,
      ik_pvalue = MXP5_pvalue,
      ik_padj = MXP5_padj
    )
  ],
  gene_map,
  by = "GeneID",
  all.x = TRUE
)

pdx2_symbol <- merge(
  pdx2[
    ,
    .(
      GeneID,
      ik_log2FC = PDX2_log2FC,
      ik_pvalue = PDX2_pvalue,
      ik_padj = PDX2_padj
    )
  ],
  gene_map,
  by = "GeneID",
  all.x = TRUE
)

get_transition_concordant <- function(ik_df, cell_name) {
  x <- merge(
    ik_df[
      !is.na(Gene) &
      !is.na(ik_log2FC) &
      !is.na(ik_padj)
    ],
    dev_transition_df[
      !is.na(dev_log2FC) &
      !is.na(dev_padj)
    ],
    by = "Gene"
  )

  x[
    ,
    cell_line := cell_name
  ]

  x[
    ,
    concordant := sign(ik_log2FC) == sign(dev_log2FC)
  ]

  x
}

transition_concordance <- rbindlist(
  list(
    get_transition_concordant(
      mxp5_symbol,
      "MXP5"
    ),
    get_transition_concordant(
      pdx2_symbol,
      "PDX2"
    )
  ),
  use.names = TRUE,
  fill = TRUE
)

concordant_summary <- transition_concordance[
  concordant == TRUE &
  ik_padj < 0.05 &
  dev_padj < 0.01 &
  abs(dev_log2FC) > 1,
  .(
    n_cell_lines = uniqueN(cell_line),
    Concordant_transitions = paste(
      sort(unique(transition)),
      collapse = ";"
    ),
    max_abs_dev_log2FC = max(
      abs(dev_log2FC),
      na.rm = TRUE
    )
  ),
  by = Gene
][
  n_cell_lines == 2
]

genes_use <- concordant_summary$Gene



healthy_stage_order <- c(
  "proB",
  "preBI",
  "preBIIL",
  "preBIIS"
)

healthy_norm <- counts(
  dds_h,
  normalized = TRUE
)

genes_use <- intersect(
  genes_use,
  rownames(healthy_norm)
)

ik_norm_dt <- fread(
  "data/rna/induction_normalized_counts.tsv.gz"
)

ik_norm_dt <- ik_norm_dt[
  !is.na(Gene) & Gene != ""
]

ik_norm_dt <- ik_norm_dt[
  !duplicated(Gene)
]

ik_mat <- as.matrix(
  ik_norm_dt[
    ,
    ..ik_samples
  ]
)

rownames(ik_mat) <- ik_norm_dt$Gene

genes_use <- intersect(
  genes_use,
  rownames(ik_mat)
)

healthy_col_order <- healthy_meta[
  order(
    factor(category, levels = healthy_stage_order),
    replicate
  ),
  sample
]

healthy_rep <- healthy_norm[
  genes_use,
  healthy_col_order,
  drop = FALSE
]

healthy_rep_z <- t(
  scale(
    t(
      log2(healthy_rep + 1)
    )
  )
)

healthy_rep_z[
  is.na(healthy_rep_z)
] <- 0

ik_col_order <- ik_meta[
  order(
    factor(condition, levels = c("CON", "IK1")),
    factor(cell_line, levels = c("MXP5", "PDX2")),
    replicate
  ),
  sample
]

ik_rep <- ik_mat[
  genes_use,
  ik_col_order,
  drop = FALSE
]

ik_rep_z <- t(
  scale(
    t(
      log2(ik_rep + 1)
    )
  )
)

ik_rep_z[
  is.na(ik_rep_z)
] <- 0


set.seed(123)

km <- kmeans(
  healthy_rep_z,
  centers = 5,
  nstart = 100
)

cluster_df <- data.table(
  Gene = rownames(healthy_rep_z),
  Cluster_raw = km$cluster
)

stage_means <- data.table(
  Gene = rownames(healthy_rep_z)
)

for (stage in healthy_stage_order) {
  samples <- healthy_meta[
    category == stage,
    sample
  ]

  stage_means[
    ,
    (stage) := rowMeans(
      healthy_rep_z[
        ,
        samples,
        drop = FALSE
      ]
    )
  ]
}

stage_means[
  ,
  Peak_stage := apply(
    .SD,
    1,
    function(x) names(x)[which.max(x)]
  ),
  .SDcols = healthy_stage_order
]

cluster_stage <- merge(
  cluster_df,
  stage_means,
  by = "Gene"
)[
  ,
  .(
    proB = mean(proB),
    preBI = mean(preBI),
    preBIIL = mean(preBIIL),
    preBIIS = mean(preBIIS)
  ),
  by = Cluster_raw
]

cluster_stage[
  ,
  Cluster_peak := apply(
    .SD,
    1,
    function(x) names(x)[which.max(x)]
  ),
  .SDcols = healthy_stage_order
]

cluster_stage[
  ,
  Cluster_peak := factor(
    Cluster_peak,
    levels = healthy_stage_order
  )
]

setorder(
  cluster_stage,
  Cluster_peak,
  Cluster_raw
)

cluster_stage[
  ,
  Cluster_ordered := seq_len(.N)
]

cluster_df <- merge(
  cluster_df,
  cluster_stage[
    ,
    .(
      Cluster_raw,
      Cluster_ordered,
      Cluster_peak
    )
  ],
  by = "Cluster_raw"
)

cluster_df <- merge(
  cluster_df,
  stage_means,
  by = "Gene"
)

cluster_df[
  ,
  Cluster := fifelse(
    Cluster_ordered %in% c(1, 2),
    "Early",
    fifelse(
      Cluster_ordered == 3,
      "mid",
      fifelse(
        Cluster_ordered == 5,
        "mid-late",
        "late"
      )
    )
  )
]

cluster_df[
  ,
  Cluster := factor(
    Cluster,
    levels = c(
      "Early",
      "mid",
      "mid-late",
      "late"
    )
  )
]

cluster_df[
  ,
  Peak_stage := factor(
    Peak_stage,
    levels = healthy_stage_order
  )
]

cluster_df[
  ,
  dev_score := preBIIS - proB
]

setorder(
  cluster_df,
  Cluster,
  Peak_stage,
  dev_score
)

cluster_df[
  ,
  Heatmap_row_order := seq_len(.N)
]

cluster_counts <- cluster_df[
  ,
  .N,
  by = Cluster
]

cluster_counts[
  ,
  percent := round(
    100 * N / sum(N)
  )
]

cluster_df <- merge(
  cluster_df,
  cluster_counts,
  by = "Cluster",
  all.x = TRUE
)

cluster_df[
  ,
  Cluster_label := paste0(
    Cluster,
    " (n=",
    N,
    ", ",
    percent,
    "%)"
  )
]

setorder(
  cluster_df,
  Heatmap_row_order
)


final_480 <- merge(
  concordant_summary,
  cluster_df[
    ,
    .(
      Gene,
      Cluster,
      Cluster_label,
      Cluster_raw,
      Cluster_ordered,
      Cluster_peak,
      Peak_stage,
      dev_score,
      Heatmap_row_order
    )
  ],
  by = "Gene"
)

final_480 <- merge(
  final_480,
  healthy_degs[
    ,
    .(
      Gene,
      healthy_log2FC = log2FoldChange,
      healthy_pvalue = pvalue,
      healthy_padj = padj
    )
  ],
  by = "Gene",
  all.x = TRUE
)

final_480 <- merge(
  final_480,
  ik_joint_symbol[
    ,
    .(
      Gene,
      MXP5_log2FC,
      MXP5_pvalue,
      MXP5_padj,
      PDX2_log2FC,
      PDX2_pvalue,
      PDX2_padj
    )
  ],
  by = "Gene",
  all.x = TRUE
)

setorder(
  final_480,
  Heatmap_row_order
)

fwrite(
  final_480,
  file.path(
    out_dir,
    "FigureS2F_developmental_IK1_concordant_genes.tsv"
  ),
  sep = "\t"
)


gene_order <- final_480$Gene

healthy_rep_z <- healthy_rep_z[
  gene_order,
  ,
  drop = FALSE
]

ik_rep_z <- ik_rep_z[
  gene_order,
  ,
  drop = FALSE
]

combined_rep <- cbind(
  healthy_rep_z,
  ik_rep_z
)

derived_dir <- "output/supplemental_figure2/derived"

dir.create(
  derived_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  list(
    genes_use = gene_order,
    healthy_rep_z = healthy_rep_z,
    ik_rep_z = ik_rep_z,
    combined_rep = combined_rep
  ),
  file.path(
    derived_dir,
    "FigureS2F_heatmap_matrices.rds"
  )
)

cat(
  "Healthy developmental DEGs:",
  nrow(healthy_degs),
  "\n"
)

cat(
  "IK1 concordant DEGs:",
  nrow(ik_joint[IK1_concordant == TRUE]),
  "\n"
)

cat(
  "Final heatmap genes:",
  nrow(final_480),
  "\n"
)

print(
  final_480[
    ,
    .N,
    by = Cluster
  ]
)
