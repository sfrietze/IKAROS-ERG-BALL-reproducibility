#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

outdir <- "output/figure7/source_data"

integration_file <- file.path(
  outdir,
  "Figure7_IK1_ERG_CRISPRi_ERG_rescue_integration.tsv.gz"
)

domain_gene_file <- file.path(
  outdir,
  "Figure7_domain_gene_IK1_ERG_CRISPRi_RNA_integration.tsv.gz"
)

domain_file <- file.path(
  outdir,
  "Figure7_domain_level_IKAROS_ERG_H3K27ac_RNA_integration.tsv.gz"
)

stopifnot(
  file.exists(integration_file),
  file.exists(domain_gene_file),
  file.exists(domain_file)
)

rna <- fread(integration_file)
dg <- fread(domain_gene_file)
dom <- fread(domain_file)

stopifnot(
  all(c(
    "gene_name",
    "IK1_class",
    "ERG_class",
    "both_down"
  ) %in% names(rna))
)

stopifnot(
  all(c(
    "gene",
    "domain_id"
  ) %in% names(dg))
)

stopifnot(
  all(c(
    "domain_id",
    "direction_class",
    "n_H3K27ac_down_rep",
    "n_IKAROS_CON_specific_rep",
    "n_ERG_CON_only_rep",
    "n_joint_IKAROS_CON_ERG_CON_rep",
    "n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep"
  ) %in% names(dom))
)

# ------------------------------------------------------------
# Define the transcriptional module
# ------------------------------------------------------------

rna[
  ,
  ERG_dependent_IK1_down :=
    IK1_class == "Down" &
    ERG_class == "Down" &
    both_down == TRUE
]

cat("\n===== MODULE SIZE =====\n")
cat(
  "ERG-dependent IK1-down:",
  sum(rna$ERG_dependent_IK1_down),
  "\n"
)

cat(
  "Shared three-experiment genes:",
  nrow(rna),
  "\n"
)

# ------------------------------------------------------------
# Domain features
# ------------------------------------------------------------

domain_features <- dom[
  ,
  .(
    domain_id,

    loss_domain =
      direction_class == "Loss",

    H3K27ac_down_domain =
      n_H3K27ac_down_rep > 0,

    IKAROS_CON_domain =
      n_IKAROS_CON_specific_rep > 0,

    ERG_CON_domain =
      n_ERG_CON_only_rep > 0,

    joint_IKAROS_ERG_domain =
      n_joint_IKAROS_CON_ERG_CON_rep > 0,

    joint_IKAROS_ERG_H3K27ac_down_domain =
      n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep > 0
  )
]

# ------------------------------------------------------------
# Map genes to differential domains
# ------------------------------------------------------------

gene_domain <- unique(
  dg[
    !is.na(gene) &
    gene != "",
    .(
      gene_name = as.character(gene),
      domain_id
    )
  ]
)

gene_domain <- merge(
  gene_domain,
  domain_features,
  by = "domain_id",
  all.x = TRUE
)

features <- c(
  "loss_domain",
  "H3K27ac_down_domain",
  "IKAROS_CON_domain",
  "ERG_CON_domain",
  "joint_IKAROS_ERG_domain",
  "joint_IKAROS_ERG_H3K27ac_down_domain"
)

# Collapse multiple domains to one row per gene:
# TRUE if the gene occurs in at least one domain carrying the feature.

gene_chrom <- gene_domain[
  ,
  c(
    list(
      n_differential_domains = uniqueN(domain_id)
    ),
    lapply(
      .SD,
      function(v) {
        any(
          v %in% TRUE,
          na.rm = TRUE
        )
      }
    )
  ),
  by = gene_name,
  .SDcols = features
]

# ------------------------------------------------------------
# Attach chromatin features to full RNA universe
# ------------------------------------------------------------

x <- merge(
  rna,
  gene_chrom,
  by = "gene_name",
  all.x = TRUE
)

x[
  is.na(n_differential_domains),
  n_differential_domains := 0L
]

for (f in features) {
  set(
    x,
    i = which(is.na(x[[f]])),
    j = f,
    value = FALSE
  )
}

# ------------------------------------------------------------
# Define comparison groups
# ------------------------------------------------------------

x[
  ,
  group_all := fifelse(
    ERG_dependent_IK1_down,
    "ERG-dependent IK1-down",
    "Other shared genes"
  )
]

x[
  ,
  group_IK1down := fifelse(
    ERG_dependent_IK1_down,
    "ERG-dependent IK1-down",
    fifelse(
      IK1_class == "Down",
      "Other IK1-down",
      NA_character_
    )
  )
]

# ------------------------------------------------------------
# Fisher helper
#
# Explicit table orientation:
#
#             Feature+   Feature-
# module          a          b
# background      c          d
#
# OR > 1 = enrichment in ERG-dependent IK1-down genes.
# ------------------------------------------------------------

run_test <- function(
  dt,
  group_col,
  module_label,
  background_label,
  feature,
  comparison
) {

  q <- dt[
    get(group_col) %in%
      c(
        module_label,
        background_label
      )
  ]

  a <- sum(
    q[[group_col]] == module_label &
    q[[feature]]
  )

  b <- sum(
    q[[group_col]] == module_label &
    !q[[feature]]
  )

  c <- sum(
    q[[group_col]] == background_label &
    q[[feature]]
  )

  d <- sum(
    q[[group_col]] == background_label &
    !q[[feature]]
  )

  tab <- matrix(
    c(
      a, b,
      c, d
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      group = c(
        "module",
        "background"
      ),
      feature = c(
        "present",
        "absent"
      )
    )
  )

  ft <- fisher.test(
    tab,
    alternative = "greater"
  )

  ft_ci <- fisher.test(
    tab,
    alternative = "two.sided",
    conf.level = 0.95
  )

  module_fraction <- a / (a + b)
  background_fraction <- c / (c + d)

  data.table(
    comparison = comparison,
    feature = feature,

    module_feature = a,
    module_total = a + b,
    module_fraction = module_fraction,

    background_feature = c,
    background_total = c + d,
    background_fraction = background_fraction,

    fold_enrichment =
      module_fraction /
      background_fraction,

    odds_ratio =
      unname(ft$estimate),

    conf_low =
      ft_ci$conf.int[1],

    conf_high =
      ft_ci$conf.int[2],

    pvalue =
      ft$p.value
  )
}

# ------------------------------------------------------------
# Primary comparison:
# 94-gene module vs all other shared genes
# ------------------------------------------------------------

all_tests <- rbindlist(
  lapply(
    features,
    function(f) {
      run_test(
        x,
        group_col = "group_all",
        module_label =
          "ERG-dependent IK1-down",
        background_label =
          "Other shared genes",
        feature = f,
        comparison =
          "module_vs_all_other_shared_genes"
      )
    }
  )
)

# ------------------------------------------------------------
# Sensitivity comparison:
# module vs other IK1-down genes
# ------------------------------------------------------------

ik1down_tests <- rbindlist(
  lapply(
    features,
    function(f) {
      run_test(
        x,
        group_col = "group_IK1down",
        module_label =
          "ERG-dependent IK1-down",
        background_label =
          "Other IK1-down",
        feature = f,
        comparison =
          "module_vs_other_IK1_down"
      )
    }
  )
)

tests <- rbind(
  all_tests,
  ik1down_tests
)

tests[
  ,
  FDR_within_comparison :=
    p.adjust(
      pvalue,
      method = "BH"
    ),
  by = comparison
]

tests[
  ,
  FDR_global :=
    p.adjust(
      pvalue,
      method = "BH"
    )
]

setorder(
  tests,
  comparison,
  FDR_within_comparison,
  pvalue
)

# ------------------------------------------------------------
# Descriptive counts
# ------------------------------------------------------------

summary_rows <- list()

for (f in features) {

  summary_rows[[length(summary_rows) + 1L]] <- x[
    ,
    .(
      feature = f,
      group =
        "ERG-dependent IK1-down",
      N =
        sum(
          ERG_dependent_IK1_down
        ),
      feature_N =
        sum(
          ERG_dependent_IK1_down &
          get(f)
        ),
      feature_percent =
        100 *
        mean(
          get(f)[
            ERG_dependent_IK1_down
          ]
        )
    )
  ]

  summary_rows[[length(summary_rows) + 1L]] <- x[
    ,
    .(
      feature = f,
      group =
        "Other shared genes",
      N =
        sum(
          !ERG_dependent_IK1_down
        ),
      feature_N =
        sum(
          !ERG_dependent_IK1_down &
          get(f)
        ),
      feature_percent =
        100 *
        mean(
          get(f)[
            !ERG_dependent_IK1_down
          ]
        )
    )
  ]

  summary_rows[[length(summary_rows) + 1L]] <- x[
    IK1_class == "Down" &
      !ERG_dependent_IK1_down,
    .(
      feature = f,
      group =
        "Other IK1-down",
      N = .N,
      feature_N =
        sum(
          get(f)
        ),
      feature_percent =
        100 *
        mean(
          get(f)
        )
    )
  ]
}

summary_dt <- rbindlist(
  summary_rows
)

# ------------------------------------------------------------
# Core mechanistic genes
# ------------------------------------------------------------

core <- x[
  ERG_dependent_IK1_down &
  joint_IKAROS_ERG_domain
]

full_architecture <- x[
  ERG_dependent_IK1_down &
  joint_IKAROS_ERG_H3K27ac_down_domain
]

# ------------------------------------------------------------
# Write outputs
# ------------------------------------------------------------

fwrite(
  tests,
  file.path(
    outdir,
    "Figure7_ERG_dependent_IK1_module_chromatin_enrichment_statistics.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    outdir,
    "Figure7_ERG_dependent_IK1_module_chromatin_enrichment_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  x,
  file.path(
    outdir,
    "Figure7_ERG_dependent_IK1_module_chromatin_enrichment_gene_universe.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  core,
  file.path(
    outdir,
    "Figure7_ERG_dependent_IK1_joint_IKAROS_ERG_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  full_architecture,
  file.path(
    outdir,
    "Figure7_ERG_dependent_IK1_full_chromatin_architecture_genes.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# Console
# ------------------------------------------------------------

cat("\n===== ANALYSIS UNIVERSE =====\n")

print(
  data.table(
    category = c(
      "Shared genes",
      "ERG-dependent IK1-down",
      "Other shared genes",
      "Other IK1-down"
    ),
    N = c(
      nrow(x),
      sum(
        x$ERG_dependent_IK1_down
      ),
      sum(
        !x$ERG_dependent_IK1_down
      ),
      sum(
        x$IK1_class == "Down" &
        !x$ERG_dependent_IK1_down
      )
    )
  )
)

cat("\n===== PRIMARY: MODULE VS ALL OTHER SHARED GENES =====\n")

print(
  tests[
    comparison ==
      "module_vs_all_other_shared_genes"
  ]
)

cat("\n===== SENSITIVITY: MODULE VS OTHER IK1-DOWN =====\n")

print(
  tests[
    comparison ==
      "module_vs_other_IK1_down"
  ]
)

cat("\n===== CORE JOINT IKAROS + ERG GENES =====\n")

print(
  core[
    ,
    .(
      gene_name,
      IK1_log2FC,
      ERG_log2FC,
      rescue_high_log2FC,
      rescue_high_padj,
      loss_domain,
      H3K27ac_down_domain,
      IKAROS_CON_domain,
      ERG_CON_domain,
      joint_IKAROS_ERG_domain,
      joint_IKAROS_ERG_H3K27ac_down_domain
    )
  ][
    order(
      -rescue_high_log2FC
    )
  ]
)

cat("\n===== FULL-ARCHITECTURE GENES =====\n")

print(
  full_architecture[
    ,
    .(
      gene_name,
      IK1_log2FC,
      ERG_log2FC,
      rescue_high_log2FC,
      rescue_high_padj
    )
  ][
    order(
      -rescue_high_log2FC
    )
  ]
)

cat("\n12j module chromatin enrichment complete.\n")
