#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
})

input_dir <- "data/figure7/M72NNN_ERG_CRISPRi"
figure_dir <- "output/figure7/figures"
source_dir <- "output/figure7/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

expr_file <- file.path(
  input_dir,
  "M72NNN-expression-matrix.tsv"
)

metadata_file <- file.path(
  input_dir,
  "M72NNN_metadata.tsv"
)

x <- fread(expr_file)
meta <- fread(metadata_file)

primary <- meta[
  primary_analysis == "yes"
]

stopifnot(
  nrow(primary) == 8L,
  all(primary$cell_line == "PDX2"),
  all(primary$replicate %in% c(1, 2))
)

## ------------------------------------------------------------
## Count matrices
## ------------------------------------------------------------

count_cols <- paste0(
  primary$sample_id,
  "_count"
)

stopifnot(
  all(count_cols %in% names(x))
)

fractional_counts <- as.matrix(
  x[, ..count_cols]
)

rownames(fractional_counts) <- x$gene_id
colnames(fractional_counts) <- primary$sample_id
storage.mode(fractional_counts) <- "numeric"

integer_counts <- round(
  fractional_counts
)

storage.mode(integer_counts) <- "integer"

## Quantify the effect of rounding.

rounding_dt <- data.table(
  sample_id = colnames(fractional_counts),
  original_sum = colSums(fractional_counts),
  rounded_sum = colSums(integer_counts),
  fractional_entries = colSums(
    abs(
      fractional_counts -
        round(fractional_counts)
    ) > 1e-8
  )
)

rounding_dt[
  ,
  rounding_sum_difference :=
    rounded_sum - original_sum
]

rounding_dt[
  ,
  rounding_percent_difference :=
    100 *
    rounding_sum_difference /
    original_sum
]

fwrite(
  rounding_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_rounding_QC.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Annotation
## ------------------------------------------------------------

anno <- unique(
  x[
    ,
    .(
      gene_id,
      gene_name,
      gene_biotype
    )
  ]
)

## ------------------------------------------------------------
## Shared result formatter
## ------------------------------------------------------------

format_deseq_result <- function(
    res,
    contrast_name
) {

  z <- as.data.table(
    as.data.frame(res),
    keep.rownames = "gene_id"
  )

  z <- merge(
    z,
    anno,
    by = "gene_id",
    all.x = TRUE
  )

  z[
    ,
    contrast := contrast_name
  ]

  z[
    ,
    significant :=
      !is.na(padj) &
      padj < 0.05 &
      abs(log2FoldChange) > 1
  ]

  setcolorder(
    z,
    c(
      "contrast",
      "gene_id",
      "gene_name",
      "gene_biotype",
      "baseMean",
      "log2FoldChange",
      "lfcSE",
      "stat",
      "pvalue",
      "padj",
      "significant"
    )
  )

  z[, abs_log2FoldChange := abs(log2FoldChange)]

  setorder(
    z,
    padj,
    -abs_log2FoldChange,
    na.last = TRUE
  )

  z[, abs_log2FoldChange := NULL]

  z
}

## ------------------------------------------------------------
## DESeq2 helper
## ------------------------------------------------------------

run_condition_contrast <- function(
    sample_dt,
    target_guides,
    control_guides,
    contrast_name
) {

  ids <- sample_dt[
    guide %in% c(
      target_guides,
      control_guides
    ),
    sample_id
  ]

  md <- copy(
    sample_dt[
      sample_id %in% ids
    ]
  )

  md[
    ,
    analysis_condition := fifelse(
      guide %in% target_guides,
      "ERG_CRISPRi",
      "control"
    )
  ]

  md[
    ,
    analysis_condition := factor(
      analysis_condition,
      levels = c(
        "control",
        "ERG_CRISPRi"
      )
    )
  ]

  md[
    ,
    replicate := factor(
      replicate
    )
  ]

  counts_sub <- integer_counts[
    ,
    md$sample_id,
    drop = FALSE
  ]

  keep <- rowSums(
    counts_sub >= 10
  ) >= 2

  counts_sub <- counts_sub[
    keep,
    ,
    drop = FALSE
  ]

  coldata <- data.frame(
    row.names = md$sample_id,
    replicate = md$replicate,
    condition = md$analysis_condition
  )

  dds <- DESeqDataSetFromMatrix(
    countData = counts_sub,
    colData = coldata,
    design = ~ replicate + condition
  )

  dds <- DESeq(
    dds,
    quiet = TRUE
  )

  res <- results(
    dds,
    contrast = c(
      "condition",
      "ERG_CRISPRi",
      "control"
    ),
    alpha = 0.05
  )

  list(
    dds = dds,
    result = format_deseq_result(
      res,
      contrast_name
    )
  )
}

## ------------------------------------------------------------
## Primary pooled analysis
## ------------------------------------------------------------

primary_fit <- run_condition_contrast(
  sample_dt = primary,
  target_guides = c(
    "ERG_g1",
    "ERG_g2"
  ),
  control_guides = c(
    "NT1",
    "NT2"
  ),
  contrast_name =
    "ERG_g1_g2_vs_NT1_NT2"
)

primary_res <- primary_fit$result

fwrite(
  primary_res,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Guide-specific analyses
## ------------------------------------------------------------

g1_fit <- run_condition_contrast(
  sample_dt = primary,
  target_guides = "ERG_g1",
  control_guides = c(
    "NT1",
    "NT2"
  ),
  contrast_name =
    "ERG_g1_vs_NT1_NT2"
)

g2_fit <- run_condition_contrast(
  sample_dt = primary,
  target_guides = "ERG_g2",
  control_guides = c(
    "NT1",
    "NT2"
  ),
  contrast_name =
    "ERG_g2_vs_NT1_NT2"
)

fwrite(
  g1_fit$result,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_ERG_g1.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  g2_fit$result,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_ERG_g2.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Control-specific sensitivity analyses
## ------------------------------------------------------------

nt1_fit <- run_condition_contrast(
  sample_dt = primary,
  target_guides = c(
    "ERG_g1",
    "ERG_g2"
  ),
  control_guides = "NT1",
  contrast_name =
    "ERG_g1_g2_vs_NT1"
)

nt2_fit <- run_condition_contrast(
  sample_dt = primary,
  target_guides = c(
    "ERG_g1",
    "ERG_g2"
  ),
  control_guides = "NT2",
  contrast_name =
    "ERG_g1_g2_vs_NT2"
)

fwrite(
  nt1_fit$result,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_vs_NT1.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  nt2_fit$result,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_vs_NT2.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## NT1 vs NT2
## ------------------------------------------------------------

control_md <- primary[
  guide %in% c(
    "NT1",
    "NT2"
  )
]

control_counts <- integer_counts[
  ,
  control_md$sample_id,
  drop = FALSE
]

keep_control <- rowSums(
  control_counts >= 10
) >= 2

control_counts <- control_counts[
  keep_control,
  ,
  drop = FALSE
]

control_coldata <- data.frame(
  row.names = control_md$sample_id,
  replicate = factor(
    control_md$replicate
  ),
  guide = factor(
    control_md$guide,
    levels = c(
      "NT1",
      "NT2"
    )
  )
)

dds_control <- DESeqDataSetFromMatrix(
  countData = control_counts,
  colData = control_coldata,
  design = ~ replicate + guide
)

dds_control <- DESeq(
  dds_control,
  quiet = TRUE
)

control_res <- format_deseq_result(
  results(
    dds_control,
    contrast = c(
      "guide",
      "NT2",
      "NT1"
    )
  ),
  "NT2_vs_NT1"
)

fwrite(
  control_res,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_NT2_vs_NT1.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## ERG g2 vs ERG g1
## ------------------------------------------------------------

erg_md <- primary[
  guide %in% c(
    "ERG_g1",
    "ERG_g2"
  )
]

erg_counts <- integer_counts[
  ,
  erg_md$sample_id,
  drop = FALSE
]

keep_erg <- rowSums(
  erg_counts >= 10
) >= 2

erg_counts <- erg_counts[
  keep_erg,
  ,
  drop = FALSE
]

erg_coldata <- data.frame(
  row.names = erg_md$sample_id,
  replicate = factor(
    erg_md$replicate
  ),
  guide = factor(
    erg_md$guide,
    levels = c(
      "ERG_g1",
      "ERG_g2"
    )
  )
)

dds_guides <- DESeqDataSetFromMatrix(
  countData = erg_counts,
  colData = erg_coldata,
  design = ~ replicate + guide
)

dds_guides <- DESeq(
  dds_guides,
  quiet = TRUE
)

guide_difference <- format_deseq_result(
  results(
    dds_guides,
    contrast = c(
      "guide",
      "ERG_g2",
      "ERG_g1"
    )
  ),
  "ERG_g2_vs_ERG_g1"
)

fwrite(
  guide_difference,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_ERG_g2_vs_g1.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## g1 vs g2 effect-size concordance
## ------------------------------------------------------------

guide_concordance <- merge(
  g1_fit$result[
    ,
    .(
      gene_id,
      gene_name,
      g1_log2FC = log2FoldChange,
      g1_padj = padj
    )
  ],
  g2_fit$result[
    ,
    .(
      gene_id,
      g2_log2FC = log2FoldChange,
      g2_padj = padj
    )
  ],
  by = "gene_id",
  all = FALSE
)

guide_concordance[
  ,
  concordant_direction :=
    sign(g1_log2FC) ==
    sign(g2_log2FC)
]

guide_cor <- cor(
  guide_concordance$g1_log2FC,
  guide_concordance$g2_log2FC,
  use = "complete.obs",
  method = "pearson"
)

guide_spearman <- cor(
  guide_concordance$g1_log2FC,
  guide_concordance$g2_log2FC,
  use = "complete.obs",
  method = "spearman"
)

fwrite(
  guide_concordance,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_guide_concordance.tsv.gz"
  ),
  sep = "\t"
)

guide_stats <- data.table(
  metric = c(
    "Pearson_r",
    "Spearman_rho",
    "concordant_direction_percent"
  ),
  value = c(
    guide_cor,
    guide_spearman,
    100 *
      mean(
        guide_concordance$concordant_direction,
        na.rm = TRUE
      )
  )
)

fwrite(
  guide_stats,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_guide_concordance_statistics.tsv"
  ),
  sep = "\t"
)

p_guide <- ggplot(
  guide_concordance,
  aes(
    x = g1_log2FC,
    y = g2_log2FC
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    linewidth = 0.4
  ) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.4
  ) +
  geom_point(
    alpha = 0.35,
    size = 1.2
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2
  ) +
  labs(
    x = "ERG g1 vs NT log2FC",
    y = "ERG g2 vs NT log2FC",
    subtitle = sprintf(
      "Pearson r = %.3f",
      guide_cor
    )
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_g1_g2_concordance.pdf"
  ),
  p_guide,
  width = 5,
  height = 5,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_g1_g2_concordance.png"
  ),
  p_guide,
  width = 5,
  height = 5,
  dpi = 300
)

## ------------------------------------------------------------
## Replicate-specific effect estimates
## ------------------------------------------------------------

norm_counts <- counts(
  primary_fit$dds,
  normalized = TRUE
)

norm_ids <- colnames(
  norm_counts
)

norm_meta <- primary[
  match(
    norm_ids,
    sample_id
  )
]

replicate_effect <- function(rep_number) {

  ids <- norm_meta[
    replicate == rep_number,
    sample_id
  ]

  z <- norm_counts[
    ,
    ids,
    drop = FALSE
  ]

  md <- norm_meta[
    sample_id %in% ids
  ]

  control_ids <- md[
    guide %in% c(
      "NT1",
      "NT2"
    ),
    sample_id
  ]

  erg_ids <- md[
    guide %in% c(
      "ERG_g1",
      "ERG_g2"
    ),
    sample_id
  ]

  control_mean <- rowMeans(
    z[
      ,
      control_ids,
      drop = FALSE
    ]
  )

  erg_mean <- rowMeans(
    z[
      ,
      erg_ids,
      drop = FALSE
    ]
  )

  data.table(
    gene_id = rownames(z),
    control_mean = control_mean,
    ERG_CRISPRi_mean = erg_mean,
    log2FC = log2(
      (erg_mean + 0.5) /
        (control_mean + 0.5)
    )
  )
}

rep1_effect <- replicate_effect(1)
rep2_effect <- replicate_effect(2)

rep_concordance <- merge(
  rep1_effect[
    ,
    .(
      gene_id,
      rep1_log2FC = log2FC
    )
  ],
  rep2_effect[
    ,
    .(
      gene_id,
      rep2_log2FC = log2FC
    )
  ],
  by = "gene_id"
)

rep_concordance <- merge(
  rep_concordance,
  anno,
  by = "gene_id",
  all.x = TRUE
)

rep_concordance[
  ,
  concordant_direction :=
    sign(rep1_log2FC) ==
    sign(rep2_log2FC)
]

rep_cor <- cor(
  rep_concordance$rep1_log2FC,
  rep_concordance$rep2_log2FC,
  use = "complete.obs",
  method = "pearson"
)

rep_spearman <- cor(
  rep_concordance$rep1_log2FC,
  rep_concordance$rep2_log2FC,
  use = "complete.obs",
  method = "spearman"
)

fwrite(
  rep_concordance,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_replicate_concordance.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  data.table(
    metric = c(
      "Pearson_r",
      "Spearman_rho",
      "concordant_direction_percent"
    ),
    value = c(
      rep_cor,
      rep_spearman,
      100 *
        mean(
          rep_concordance$concordant_direction,
          na.rm = TRUE
        )
    )
  ),
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_replicate_concordance_statistics.tsv"
  ),
  sep = "\t"
)

p_rep <- ggplot(
  rep_concordance,
  aes(
    x = rep1_log2FC,
    y = rep2_log2FC
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    linewidth = 0.4
  ) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.4
  ) +
  geom_point(
    alpha = 0.35,
    size = 1.2
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2
  ) +
  labs(
    x = "rep1 ERG CRISPRi effect",
    y = "rep2 ERG CRISPRi effect",
    subtitle = sprintf(
      "Pearson r = %.3f",
      rep_cor
    )
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_rep1_rep2_concordance.pdf"
  ),
  p_rep,
  width = 5,
  height = 5,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_rep1_rep2_concordance.png"
  ),
  p_rep,
  width = 5,
  height = 5,
  dpi = 300
)

## ------------------------------------------------------------
## edgeR sensitivity on ORIGINAL fractional counts
## ------------------------------------------------------------

edge_meta <- primary[
  match(
    colnames(fractional_counts),
    sample_id
  )
]

edge_meta[
  ,
  replicate := factor(
    replicate
  )
]

edge_meta[
  ,
  condition := factor(
    condition,
    levels = c(
      "control",
      "ERG_CRISPRi"
    )
  )
]

dge <- DGEList(
  counts = fractional_counts
)

design <- model.matrix(
  ~ replicate + condition,
  data = edge_meta
)

keep_edge <- filterByExpr(
  dge,
  design = design
)

dge <- dge[
  keep_edge,
  ,
  keep.lib.sizes = FALSE
]

dge <- calcNormFactors(
  dge
)

dge <- estimateDisp(
  dge,
  design
)

fit <- glmQLFit(
  dge,
  design,
  robust = TRUE
)

coef_name <- grep(
  "^conditionERG_CRISPRi$",
  colnames(design)
)

stopifnot(
  length(coef_name) == 1L
)

qlf <- glmQLFTest(
  fit,
  coef = coef_name
)

edge_res <- as.data.table(
  topTags(
    qlf,
    n = Inf,
    sort.by = "PValue"
  )$table,
  keep.rownames = "gene_id"
)

edge_res <- merge(
  edge_res,
  anno,
  by = "gene_id",
  all.x = TRUE
)

setnames(
  edge_res,
  c(
    "logFC",
    "logCPM",
    "F",
    "PValue",
    "FDR"
  ),
  c(
    "log2FoldChange",
    "logCPM",
    "F_statistic",
    "pvalue",
    "padj"
  )
)

edge_res[
  ,
  significant :=
    padj < 0.05 &
    abs(log2FoldChange) > 1
]

fwrite(
  edge_res,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_edgeR_fractional_counts_primary.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## DESeq2 vs edgeR sensitivity
## ------------------------------------------------------------

method_compare <- merge(
  primary_res[
    ,
    .(
      gene_id,
      gene_name,
      DESeq2_log2FC = log2FoldChange,
      DESeq2_padj = padj
    )
  ],
  edge_res[
    ,
    .(
      gene_id,
      edgeR_log2FC = log2FoldChange,
      edgeR_FDR = padj
    )
  ],
  by = "gene_id"
)

method_cor <- cor(
  method_compare$DESeq2_log2FC,
  method_compare$edgeR_log2FC,
  use = "complete.obs",
  method = "pearson"
)

method_spearman <- cor(
  method_compare$DESeq2_log2FC,
  method_compare$edgeR_log2FC,
  use = "complete.obs",
  method = "spearman"
)

fwrite(
  method_compare,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_edgeR_concordance.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  data.table(
    metric = c(
      "Pearson_r",
      "Spearman_rho"
    ),
    value = c(
      method_cor,
      method_spearman
    )
  ),
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_edgeR_concordance_statistics.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Primary volcano
## ------------------------------------------------------------

volcano_dt <- copy(
  primary_res
)

volcano_dt[
  ,
  category := fifelse(
    significant &
      log2FoldChange > 1,
    "Up",
    fifelse(
      significant &
        log2FoldChange < -1,
      "Down",
      "Not significant"
    )
  )
]

label_genes <- unique(
  c(
    "ERG",
    volcano_dt[
      significant == TRUE
    ][
      order(padj)
    ][
      1:min(.N, 15),
      gene_name
    ]
  )
)

volcano_dt[
  ,
  label := fifelse(
    gene_name %in% label_genes,
    gene_name,
    NA_character_
  )
]

p_volcano <- ggplot(
  volcano_dt,
  aes(
    x = log2FoldChange,
    y = -log10(padj)
  )
) +
  geom_point(
    aes(
      color = category
    ),
    alpha = 0.55,
    size = 1.4
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = 2,
    linewidth = 0.4
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = 2,
    linewidth = 0.4
  ) +
  geom_text_repel(
    aes(
      label = label
    ),
    size = 3,
    max.overlaps = Inf,
    na.rm = TRUE
  ) +
  labs(
    x = "log2 fold change",
    y = "-log10 adjusted P value",
    color = NULL
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_primary_volcano.pdf"
  ),
  p_volcano,
  width = 5.5,
  height = 5,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_primary_volcano.png"
  ),
  p_volcano,
  width = 5.5,
  height = 5,
  dpi = 300
)

## ------------------------------------------------------------
## ERG across all contrasts
## ------------------------------------------------------------

erg_summary <- rbindlist(
  list(
    primary_res[
      gene_name == "ERG"
    ],
    g1_fit$result[
      gene_name == "ERG"
    ],
    g2_fit$result[
      gene_name == "ERG"
    ],
    nt1_fit$result[
      gene_name == "ERG"
    ],
    nt2_fit$result[
      gene_name == "ERG"
    ],
    control_res[
      gene_name == "ERG"
    ],
    guide_difference[
      gene_name == "ERG"
    ]
  ),
  fill = TRUE
)

fwrite(
  erg_summary,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ERG_all_contrasts.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Analysis summary
## ------------------------------------------------------------

contrast_summary <- rbindlist(
  list(
    primary_res[
      ,
      .(
        contrast = unique(contrast),
        genes_tested = .N,
        significant = sum(
          significant,
          na.rm = TRUE
        ),
        up = sum(
          significant &
            log2FoldChange > 1,
          na.rm = TRUE
        ),
        down = sum(
          significant &
            log2FoldChange < -1,
          na.rm = TRUE
        )
      )
    ],
    g1_fit$result[
      ,
      .(
        contrast = unique(contrast),
        genes_tested = .N,
        significant = sum(
          significant,
          na.rm = TRUE
        ),
        up = sum(
          significant &
            log2FoldChange > 1,
          na.rm = TRUE
        ),
        down = sum(
          significant &
            log2FoldChange < -1,
          na.rm = TRUE
        )
      )
    ],
    g2_fit$result[
      ,
      .(
        contrast = unique(contrast),
        genes_tested = .N,
        significant = sum(
          significant,
          na.rm = TRUE
        ),
        up = sum(
          significant &
            log2FoldChange > 1,
          na.rm = TRUE
        ),
        down = sum(
          significant &
            log2FoldChange < -1,
          na.rm = TRUE
        )
      )
    ],
    nt1_fit$result[
      ,
      .(
        contrast = unique(contrast),
        genes_tested = .N,
        significant = sum(
          significant,
          na.rm = TRUE
        ),
        up = sum(
          significant &
            log2FoldChange > 1,
          na.rm = TRUE
        ),
        down = sum(
          significant &
            log2FoldChange < -1,
          na.rm = TRUE
        )
      )
    ],
    nt2_fit$result[
      ,
      .(
        contrast = unique(contrast),
        genes_tested = .N,
        significant = sum(
          significant,
          na.rm = TRUE
        ),
        up = sum(
          significant &
            log2FoldChange > 1,
          na.rm = TRUE
        ),
        down = sum(
          significant &
            log2FoldChange < -1,
          na.rm = TRUE
        )
      )
    ],
    control_res[
      ,
      .(
        contrast = unique(contrast),
        genes_tested = .N,
        significant = sum(
          significant,
          na.rm = TRUE
        ),
        up = sum(
          significant &
            log2FoldChange > 1,
          na.rm = TRUE
        ),
        down = sum(
          significant &
            log2FoldChange < -1,
          na.rm = TRUE
        )
      )
    ],
    guide_difference[
      ,
      .(
        contrast = unique(contrast),
        genes_tested = .N,
        significant = sum(
          significant,
          na.rm = TRUE
        ),
        up = sum(
          significant &
            log2FoldChange > 1,
          na.rm = TRUE
        ),
        down = sum(
          significant &
            log2FoldChange < -1,
          na.rm = TRUE
        )
      )
    ]
  )
)

fwrite(
  contrast_summary,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_contrast_summary.tsv"
  ),
  sep = "\t"
)

cat("\n===== PRIMARY ERG CRISPRi ANALYSIS =====\n")

print(
  contrast_summary
)

cat("\n===== ERG RESULTS =====\n")

print(
  erg_summary[
    ,
    .(
      contrast,
      log2FoldChange,
      pvalue,
      padj
    )
  ]
)

cat("\n===== GUIDE CONCORDANCE =====\n")
print(guide_stats)

cat("\n===== REPLICATE CONCORDANCE =====\n")
cat("Pearson r:", rep_cor, "\n")
cat("Spearman rho:", rep_spearman, "\n")

cat("\n===== DESEQ2 vs edgeR =====\n")
cat("Pearson r:", method_cor, "\n")
cat("Spearman rho:", method_spearman, "\n")

cat("\n===== ROUNDING QC =====\n")
print(rounding_dt)

cat("\nPrimary analysis complete.\n")
