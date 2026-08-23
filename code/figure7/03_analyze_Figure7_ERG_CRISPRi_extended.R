#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
})

input_dir <- "data/figure7/M72NNN_ERG_CRISPRi"
figure_dir <- "output/figure7/figures"
source_dir <- "output/figure7/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

x <- fread(
  file.path(
    input_dir,
    "M72NNN-expression-matrix.tsv"
  )
)

meta <- fread(
  file.path(
    input_dir,
    "M72NNN_metadata.tsv"
  )
)

anno <- unique(
  x[, .(
    gene_id,
    gene_name,
    gene_biotype
  )]
)

## ------------------------------------------------------------
## Complete count and CPM matrices
## ------------------------------------------------------------

count_cols <- paste0(
  meta$sample_id,
  "_count"
)

cpm_cols <- paste0(
  meta$sample_id,
  "_cpm"
)

stopifnot(
  all(count_cols %in% names(x)),
  all(cpm_cols %in% names(x))
)

count_mat <- as.matrix(
  x[, ..count_cols]
)

cpm_mat <- as.matrix(
  x[, ..cpm_cols]
)

rownames(count_mat) <- x$gene_id
rownames(cpm_mat) <- x$gene_id

colnames(count_mat) <- meta$sample_id
colnames(cpm_mat) <- meta$sample_id

storage.mode(count_mat) <- "numeric"
storage.mode(cpm_mat) <- "numeric"

## DESeq2 integer representation.
integer_mat <- round(count_mat)
storage.mode(integer_mat) <- "integer"

## ------------------------------------------------------------
## DESeq2 sensitivity helper
## ------------------------------------------------------------

run_pdx2 <- function(
    sample_ids,
    analysis_name
) {

  md <- copy(
    meta[
      sample_id %in% sample_ids
    ]
  )

  md <- md[
    guide %in% c(
      "NT1",
      "NT2",
      "ERG_g1",
      "ERG_g2"
    )
  ]

  setorder(
    md,
    sample_number
  )

  md[
    ,
    condition := factor(
      condition,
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

  counts_sub <- integer_mat[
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
    condition = md$condition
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
    analysis := analysis_name
  ]

  z[
    ,
    significant :=
      !is.na(padj) &
      padj < 0.05 &
      abs(log2FoldChange) > 1
  ]

  list(
    result = z,
    dds = dds,
    metadata = md
  )
}

## ------------------------------------------------------------
## Three PDX2 analysis sets
## ------------------------------------------------------------

primary_ids <- paste0(
  "M72NNN_",
  1:8
)

extended_all_ids <- c(
  primary_ids,
  "M72NNN_10",
  "M72NNN_11",
  "M72NNN_12"
)

extended_no11_ids <- c(
  primary_ids,
  "M72NNN_10",
  "M72NNN_12"
)

primary <- run_pdx2(
  primary_ids,
  "primary_rep1_rep2"
)

extended_all <- run_pdx2(
  extended_all_ids,
  "extended_rep1_rep2_rep3_with_11"
)

extended_no11 <- run_pdx2(
  extended_no11_ids,
  "extended_rep1_rep2_rep3_without_11"
)

fwrite(
  extended_all$result,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_extended_with_sample11.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  extended_no11$result,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_DESeq2_extended_without_sample11.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Compare effect sizes to primary analysis
## ------------------------------------------------------------

compare <- Reduce(
  function(a, b) {
    merge(
      a,
      b,
      by = c(
        "gene_id",
        "gene_name"
      ),
      all = FALSE
    )
  },
  list(
    primary$result[
      ,
      .(
        gene_id,
        gene_name,
        primary_log2FC = log2FoldChange,
        primary_padj = padj
      )
    ],
    extended_all$result[
      ,
      .(
        gene_id,
        gene_name,
        extended_with11_log2FC =
          log2FoldChange,
        extended_with11_padj =
          padj
      )
    ],
    extended_no11$result[
      ,
      .(
        gene_id,
        gene_name,
        extended_without11_log2FC =
          log2FoldChange,
        extended_without11_padj =
          padj
      )
    ]
  )
)

fwrite(
  compare,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_extended_PDX2_concordance.tsv.gz"
  ),
  sep = "\t"
)

r_with11 <- cor(
  compare$primary_log2FC,
  compare$extended_with11_log2FC,
  use = "complete.obs",
  method = "pearson"
)

r_without11 <- cor(
  compare$primary_log2FC,
  compare$extended_without11_log2FC,
  use = "complete.obs",
  method = "pearson"
)

rho_with11 <- cor(
  compare$primary_log2FC,
  compare$extended_with11_log2FC,
  use = "complete.obs",
  method = "spearman"
)

rho_without11 <- cor(
  compare$primary_log2FC,
  compare$extended_without11_log2FC,
  use = "complete.obs",
  method = "spearman"
)

extended_stats <- data.table(
  comparison = c(
    "primary_vs_extended_with_sample11",
    "primary_vs_extended_without_sample11"
  ),
  Pearson_r = c(
    r_with11,
    r_without11
  ),
  Spearman_rho = c(
    rho_with11,
    rho_without11
  )
)

fwrite(
  extended_stats,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_extended_PDX2_concordance_statistics.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## DEG summary
## ------------------------------------------------------------

summarize_result <- function(z) {

  z[
    ,
    .(
      analysis = unique(analysis),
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
}

summary_dt <- rbindlist(
  list(
    summarize_result(
      primary$result
    ),
    summarize_result(
      extended_all$result
    ),
    summarize_result(
      extended_no11$result
    )
  )
)

fwrite(
  summary_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_extended_PDX2_summary.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## ERG result across PDX2 models
## ------------------------------------------------------------

erg_models <- rbindlist(
  list(
    primary$result[
      gene_name == "ERG",
      .(
        analysis,
        baseMean,
        log2FoldChange,
        pvalue,
        padj
      )
    ],
    extended_all$result[
      gene_name == "ERG",
      .(
        analysis,
        baseMean,
        log2FoldChange,
        pvalue,
        padj
      )
    ],
    extended_no11$result[
      gene_name == "ERG",
      .(
        analysis,
        baseMean,
        log2FoldChange,
        pvalue,
        padj
      )
    ]
  )
)

fwrite(
  erg_models,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ERG_extended_PDX2_models.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## PDX2 rep3 descriptive data
## ------------------------------------------------------------

erg_id <- anno[
  gene_name == "ERG",
  gene_id
]

stopifnot(
  length(erg_id) == 1L
)

rep3_ids <- c(
  "M72NNN_10",
  "M72NNN_11",
  "M72NNN_12"
)

rep3_dt <- copy(
  meta[
    sample_id %in% rep3_ids
  ]
)

rep3_dt[
  ,
  ERG_count := as.numeric(
    count_mat[
      erg_id,
      sample_id
    ]
  ),
  by = sample_id
]

rep3_dt[
  ,
  ERG_CPM := as.numeric(
    cpm_mat[
      erg_id,
      sample_id
    ]
  ),
  by = sample_id
]

fwrite(
  rep3_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_PDX2_rep3_descriptive.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## CD19 descriptive comparisons
## ------------------------------------------------------------

cd19_ids <- meta[
  guide == "CD19",
  sample_id
]

cd19_dt <- copy(
  meta[
    sample_id %in% cd19_ids
  ]
)

cd19_dt[
  ,
  ERG_count := as.numeric(
    count_mat[
      erg_id,
      sample_id
    ]
  ),
  by = sample_id
]

cd19_dt[
  ,
  ERG_CPM := as.numeric(
    cpm_mat[
      erg_id,
      sample_id
    ]
  ),
  by = sample_id
]

fwrite(
  cd19_dt,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_CD19_controls_descriptive.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## TOM1 descriptive guide effects
## ------------------------------------------------------------

tom1 <- copy(
  meta[
    cell_line == "TOM1"
  ]
)

tom1_counts <- cpm_mat[
  ,
  tom1$sample_id,
  drop = FALSE
]

nt2_id <- tom1[
  guide == "NT2",
  sample_id
]

stopifnot(
  length(nt2_id) == 1L
)

tom1_effects <- rbindlist(
  lapply(
    c(
      "CD19",
      "ERG_g1",
      "ERG_g2"
    ),
    function(g) {

      id <- tom1[
        guide == g,
        sample_id
      ]

      stopifnot(
        length(id) == 1L
      )

      data.table(
        gene_id = rownames(
          tom1_counts
        ),
        comparator = g,
        log2FC_vs_NT2 = log2(
          (
            tom1_counts[, id] +
              0.1
          ) /
          (
            tom1_counts[, nt2_id] +
              0.1
          )
        )
      )
    }
  )
)

tom1_effects <- merge(
  tom1_effects,
  anno,
  by = "gene_id",
  all.x = TRUE
)

fwrite(
  tom1_effects,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_TOM1_descriptive_effects.tsv.gz"
  ),
  sep = "\t"
)

tom1_erg <- tom1_effects[
  gene_name == "ERG"
]

fwrite(
  tom1_erg,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_TOM1_ERG_effects.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Concordance plots
## ------------------------------------------------------------

p_with11 <- ggplot(
  compare,
  aes(
    x = primary_log2FC,
    y = extended_with11_log2FC
  )
) +
  geom_point(
    alpha = 0.3,
    size = 1
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2
  ) +
  labs(
    x = "Primary PDX2 log2FC",
    y = "Extended PDX2 log2FC\nincluding sample 11",
    subtitle = sprintf(
      "Pearson r = %.3f",
      r_with11
    )
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_primary_vs_extended_with_sample11.pdf"
  ),
  p_with11,
  width = 5,
  height = 5,
  device = cairo_pdf
)

p_without11 <- ggplot(
  compare,
  aes(
    x = primary_log2FC,
    y = extended_without11_log2FC
  )
) +
  geom_point(
    alpha = 0.3,
    size = 1
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2
  ) +
  labs(
    x = "Primary PDX2 log2FC",
    y = "Extended PDX2 log2FC\nexcluding sample 11",
    subtitle = sprintf(
      "Pearson r = %.3f",
      r_without11
    )
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_primary_vs_extended_without_sample11.pdf"
  ),
  p_without11,
  width = 5,
  height = 5,
  device = cairo_pdf
)

## ------------------------------------------------------------
## Console report
## ------------------------------------------------------------

cat(
  "\n===== EXTENDED PDX2 ANALYSES =====\n"
)

print(
  summary_dt
)

cat(
  "\n===== PRIMARY / EXTENDED CONCORDANCE =====\n"
)

print(
  extended_stats
)

cat(
  "\n===== ERG ACROSS PDX2 MODELS =====\n"
)

print(
  erg_models
)

cat(
  "\n===== REP3 ERG =====\n"
)

print(
  rep3_dt[
    ,
    .(
      sample_id,
      guide,
      qc_flag_vendor,
      ERG_count,
      ERG_CPM
    )
  ]
)

cat(
  "\n===== TOM1 ERG EFFECTS =====\n"
)

print(
  tom1_erg[
    ,
    .(
      comparator,
      log2FC_vs_NT2
    )
  ]
)

cat(
  "\nExtended M72NNN analysis complete.\n"
)
