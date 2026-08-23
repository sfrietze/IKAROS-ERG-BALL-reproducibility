#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

outdir <- "output/figure7/source_data"

## ------------------------------------------------------------
## Inputs
## ------------------------------------------------------------

rescue_file <- file.path(
  outdir,
  "Figure7_IK1_ERG_CRISPRi_ERG_rescue_integration.tsv.gz"
)

domain_gene_file <- file.path(
  outdir,
  "Figure7_domain_gene_IK1_ERG_CRISPRi_RNA_integration.tsv.gz"
)

domain_file <- file.path(
  outdir,
  "Figure7_domain_level_IKAROS_ERG_integration.tsv.gz"
)

stopifnot(file.exists(rescue_file))
stopifnot(file.exists(domain_gene_file))

## 12e may have written the domain table under a slightly different name.
## Search only if the expected path is absent.

if (!file.exists(domain_file)) {

  candidates <- list.files(
    outdir,
    pattern = "domain.*IKAROS.*ERG.*integration.*tsv",
    full.names = TRUE,
    ignore.case = TRUE
  )

  candidates <- candidates[
    !grepl("domain_gene", basename(candidates))
  ]

  if (length(candidates) != 1L) {
    cat("\nCandidate domain files:\n")
    print(candidates)

    stop(
      "Could not uniquely identify the 12e domain-level integration table."
    )
  }

  domain_file <- candidates[1]
}

cat("Using rescue table:\n", rescue_file, "\n")
cat("Using domain-gene table:\n", domain_gene_file, "\n")
cat("Using domain table:\n", domain_file, "\n\n")

rescue <- fread(rescue_file)
dg <- fread(domain_gene_file)
dom <- fread(domain_file)

cat("===== RESCUE COLUMNS =====\n")
print(names(rescue))

cat("\n===== DOMAIN-GENE COLUMNS =====\n")
print(names(dg))

cat("\n===== DOMAIN COLUMNS =====\n")
print(names(dom))

## ------------------------------------------------------------
## Validate rescue table
## ------------------------------------------------------------

stopifnot(
  all(
    c(
      "gene_name",
      "IK1_class",
      "ERG_class",
      "both_down",
      "module",
      "rescue_low_log2FC",
      "rescue_low_padj",
      "rescue_high_log2FC",
      "rescue_high_padj"
    ) %in% names(rescue)
  )
)

## Restrict analysis to IK1-down genes used in 12g.
r <- rescue[
  IK1_class == "Down"
]

r[
  ,
  module_12h := fifelse(
    both_down,
    "ERG-dependent IK1-down",
    "Other IK1-down"
  )
]

## Rescue definitions.
##
## Directional:
##   positive log2FC after ERG-ERT2 activation.
##
## Significant:
##   positive log2FC AND padj < 0.05.
##
## We retain both because the module-level result in 12g was based on
## directional shifts, while individual-gene significance is stricter.

r[
  ,
  rescue_low_positive :=
    is.finite(rescue_low_log2FC) &
    rescue_low_log2FC > 0
]

r[
  ,
  rescue_high_positive :=
    is.finite(rescue_high_log2FC) &
    rescue_high_log2FC > 0
]

r[
  ,
  rescue_low_significant :=
    rescue_low_positive &
    !is.na(rescue_low_padj) &
    rescue_low_padj < 0.05
]

r[
  ,
  rescue_high_significant :=
    rescue_high_positive &
    !is.na(rescue_high_padj) &
    rescue_high_padj < 0.05
]

## ------------------------------------------------------------
## Determine gene column in domain-gene table
## ------------------------------------------------------------

gene_candidates <- c(
  "gene_name",
  "Gene",
  "gene",
  "gene_symbol"
)

gene_col <- gene_candidates[
  gene_candidates %in% names(dg)
][1]

if (is.na(gene_col)) {
  stop(
    "Could not identify gene-symbol column in domain-gene table."
  )
}

setnames(
  dg,
  gene_col,
  "gene_name_dg"
)

## Need domain_id in both tables.
stopifnot("domain_id" %in% names(dg))
stopifnot("domain_id" %in% names(dom))

## ------------------------------------------------------------
## Build clean domain feature table
## ------------------------------------------------------------

## Helper: safely obtain numeric column or zeros.

get_num <- function(dt, nm) {
  if (nm %in% names(dt)) {
    as.numeric(dt[[nm]])
  } else {
    rep(0, nrow(dt))
  }
}

get_chr <- function(dt, nm) {
  if (nm %in% names(dt)) {
    as.character(dt[[nm]])
  } else {
    rep(NA_character_, nrow(dt))
  }
}

domain_features <- data.table(
  domain_id = dom$domain_id,
  direction_class = get_chr(
    dom,
    "direction_class"
  ),
  n_H3K27ac_down = get_num(
    dom,
    "n_H3K27ac_down_rep"
  ),
  n_IKAROS_CON = get_num(
    dom,
    "n_IKAROS_CON_specific_rep"
  ),
  n_ERG_CON = get_num(
    dom,
    "n_ERG_CON_only_rep"
  ),
  n_joint_IKAROS_ERG = get_num(
    dom,
    "n_joint_IKAROS_CON_ERG_CON_rep"
  ),
  n_joint_IKAROS_ERG_H3K27ac_down = get_num(
    dom,
    "n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep"
  )
)

domain_features[
  ,
  loss_domain :=
    direction_class == "Loss"
]

domain_features[
  ,
  H3K27ac_down_domain :=
    n_H3K27ac_down > 0
]

domain_features[
  ,
  IKAROS_CON_domain :=
    n_IKAROS_CON > 0
]

domain_features[
  ,
  ERG_CON_domain :=
    n_ERG_CON > 0
]

domain_features[
  ,
  joint_IKAROS_ERG_domain :=
    n_joint_IKAROS_ERG > 0
]

domain_features[
  ,
  joint_IKAROS_ERG_H3K27ac_down_domain :=
    n_joint_IKAROS_ERG_H3K27ac_down > 0
]

## ------------------------------------------------------------
## Attach domain features to genes
## ------------------------------------------------------------

gene_domain <- unique(
  dg[
    !is.na(gene_name_dg) &
    gene_name_dg != "",
    .(
      gene_name = gene_name_dg,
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

## A gene can potentially occur in more than one domain.
## Collapse to gene-level ANY-domain indicators.

gene_chrom <- gene_domain[
  ,
  .(
    n_domains = uniqueN(domain_id),

    loss_domain =
      any(loss_domain %in% TRUE, na.rm = TRUE),

    H3K27ac_down_domain =
      any(H3K27ac_down_domain %in% TRUE, na.rm = TRUE),

    IKAROS_CON_domain =
      any(IKAROS_CON_domain %in% TRUE, na.rm = TRUE),

    ERG_CON_domain =
      any(ERG_CON_domain %in% TRUE, na.rm = TRUE),

    joint_IKAROS_ERG_domain =
      any(
        joint_IKAROS_ERG_domain %in% TRUE,
        na.rm = TRUE
      ),

    joint_IKAROS_ERG_H3K27ac_down_domain =
      any(
        joint_IKAROS_ERG_H3K27ac_down_domain %in% TRUE,
        na.rm = TRUE
      )
  ),
  by = gene_name
]

## ------------------------------------------------------------
## Merge with transcriptomic/rescue table
## ------------------------------------------------------------

x <- merge(
  r,
  gene_chrom,
  by = "gene_name",
  all.x = TRUE
)

feature_cols <- c(
  "loss_domain",
  "H3K27ac_down_domain",
  "IKAROS_CON_domain",
  "ERG_CON_domain",
  "joint_IKAROS_ERG_domain",
  "joint_IKAROS_ERG_H3K27ac_down_domain"
)

## Genes not assigned to one of the differential domains are FALSE,
## rather than missing, for these domain-level tests.

x[
  is.na(n_domains),
  n_domains := 0L
]

for (f in feature_cols) {
  set(
    x,
    i = which(is.na(x[[f]])),
    j = f,
    value = FALSE
  )
}

## ------------------------------------------------------------
## Fisher-test helper
## ------------------------------------------------------------

run_feature_test <- function(
  dt,
  group_col,
  group1,
  group2,
  feature,
  comparison
) {

  q <- dt[
    get(group_col) %in% c(group1, group2)
  ]

  g1 <- q[get(group_col) == group1]
  g2 <- q[get(group_col) == group2]

  a <- sum(g1[[feature]] %in% TRUE)
  b <- sum(!(g1[[feature]] %in% TRUE))

  c <- sum(g2[[feature]] %in% TRUE)
  d <- sum(!(g2[[feature]] %in% TRUE))

  mat <- matrix(
    c(a, b, c, d),
    nrow = 2,
    byrow = TRUE
  )

  ft <- fisher.test(
    mat,
    alternative = "greater"
  )

  data.table(
    comparison = comparison,
    feature = feature,
    group1 = group1,
    group2 = group2,
    group1_feature = a,
    group1_total = a + b,
    group1_fraction = a / (a + b),
    group2_feature = c,
    group2_total = c + d,
    group2_fraction = c / (c + d),
    odds_ratio = unname(ft$estimate),
    conf_low = ft$conf.int[1],
    conf_high = ft$conf.int[2],
    pvalue = ft$p.value
  )
}

## ------------------------------------------------------------
## TEST 1
## 94-gene module versus other IK1-down genes
## ------------------------------------------------------------

module_tests <- rbindlist(
  lapply(
    feature_cols,
    function(f) {
      run_feature_test(
        x,
        group_col = "module_12h",
        group1 = "ERG-dependent IK1-down",
        group2 = "Other IK1-down",
        feature = f,
        comparison =
          "ERG-dependent_vs_other_IK1-down"
      )
    }
  )
)

module_tests[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

## ------------------------------------------------------------
## TEST 2
## Within the 94-gene module:
## high-dose positive rescue versus non-positive rescue
## ------------------------------------------------------------

m94 <- x[
  module_12h == "ERG-dependent IK1-down"
]

m94[
  ,
  high_rescue_direction :=
    fifelse(
      rescue_high_positive,
      "Positive",
      "Not_positive"
    )
]

high_direction_tests <- rbindlist(
  lapply(
    feature_cols,
    function(f) {
      run_feature_test(
        m94,
        group_col = "high_rescue_direction",
        group1 = "Positive",
        group2 = "Not_positive",
        feature = f,
        comparison =
          "ERG_module_high_rescue_positive_vs_not"
      )
    }
  )
)

high_direction_tests[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

## ------------------------------------------------------------
## TEST 3
## Within the 94-gene module:
## significant high-dose rescue versus all others
## ------------------------------------------------------------

m94[
  ,
  high_rescue_significance :=
    fifelse(
      rescue_high_significant,
      "Significant_positive",
      "Other"
    )
]

high_sig_tests <- rbindlist(
  lapply(
    feature_cols,
    function(f) {
      run_feature_test(
        m94,
        group_col = "high_rescue_significance",
        group1 = "Significant_positive",
        group2 = "Other",
        feature = f,
        comparison =
          "ERG_module_high_rescue_significant_vs_other"
      )
    }
  )
)

high_sig_tests[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

## ------------------------------------------------------------
## Descriptive summaries
## ------------------------------------------------------------

module_summary <- rbindlist(
  lapply(
    feature_cols,
    function(f) {
      x[
        ,
        .(
          N = .N,
          feature_N =
            sum(get(f) %in% TRUE),
          feature_percent =
            100 * mean(get(f) %in% TRUE)
        ),
        by = module_12h
      ][
        ,
        feature := f
      ]
    }
  ),
  fill = TRUE
)

setcolorder(
  module_summary,
  c(
    "feature",
    "module_12h",
    "N",
    "feature_N",
    "feature_percent"
  )
)

rescue_summary <- rbindlist(
  lapply(
    feature_cols,
    function(f) {

      a <- m94[
        ,
        .(
          N = .N,
          feature_N =
            sum(get(f) %in% TRUE),
          feature_percent =
            100 * mean(get(f) %in% TRUE)
        ),
        by = high_rescue_direction
      ]

      a[
        ,
        feature := f
      ]

      a
    }
  ),
  fill = TRUE
)

setcolorder(
  rescue_summary,
  c(
    "feature",
    "high_rescue_direction",
    "N",
    "feature_N",
    "feature_percent"
  )
)

## ------------------------------------------------------------
## Gene-level mechanistic ranking
## ------------------------------------------------------------

## A simple annotation count, not a statistical score.
## Useful for inspecting loci; do not interpret as an effect size.

x[
  ,
  chromatin_feature_count :=
    rowSums(
      as.data.frame(
        .SD
      ),
      na.rm = TRUE
    ),
  .SDcols = feature_cols
]

candidate_genes <- x[
  module_12h == "ERG-dependent IK1-down"
]

setorder(
  candidate_genes,
  -chromatin_feature_count,
  -rescue_high_log2FC,
  IK1_log2FC
)

## ------------------------------------------------------------
## ITGA6 / selected loci
## ------------------------------------------------------------

selected_genes <- c(
  "ITGA6",
  "CD34",
  "IL6R",
  "CCND2",
  "INPP4B",
  "CSF1R",
  "ERG",
  "IL7R"
)

selected <- x[
  gene_name %in% selected_genes
]

selected[
  ,
  sort_order :=
    match(
      gene_name,
      selected_genes
    )
]

setorder(
  selected,
  sort_order
)

selected[
  ,
  sort_order := NULL
]

## ------------------------------------------------------------
## Write outputs
## ------------------------------------------------------------

fwrite(
  x,
  file.path(
    outdir,
    "Figure7_ERG_module_chromatin_gene_integration.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  module_summary,
  file.path(
    outdir,
    "Figure7_ERG_module_chromatin_feature_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  module_tests,
  file.path(
    outdir,
    "Figure7_ERG_module_chromatin_enrichment_statistics.tsv"
  ),
  sep = "\t"
)

fwrite(
  rescue_summary,
  file.path(
    outdir,
    "Figure7_ERG_module_high_rescue_chromatin_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  high_direction_tests,
  file.path(
    outdir,
    "Figure7_ERG_module_high_rescue_chromatin_statistics.tsv"
  ),
  sep = "\t"
)

fwrite(
  high_sig_tests,
  file.path(
    outdir,
    "Figure7_ERG_module_high_significant_rescue_chromatin_statistics.tsv"
  ),
  sep = "\t"
)

fwrite(
  candidate_genes,
  file.path(
    outdir,
    "Figure7_ERG_module_mechanistic_candidate_genes.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  selected,
  file.path(
    outdir,
    "Figure7_ERG_module_selected_loci_chromatin.tsv"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Console
## ------------------------------------------------------------

cat("\n===== ANALYSIS COUNTS =====\n")
print(
  x[
    ,
    .N,
    by = module_12h
  ]
)

cat("\n===== ERG-DEPENDENT IK1-DOWN MODULE CHROMATIN SUMMARY =====\n")
print(
  module_summary[
    module_12h == "ERG-dependent IK1-down"
  ]
)

cat("\n===== MODULE VS OTHER IK1-DOWN =====\n")
print(
  module_tests[
    order(FDR)
  ]
)

cat("\n===== HIGH-DOSE RESCUE WITHIN ERG-DEPENDENT IK1-DOWN MODULE =====\n")
print(
  m94[
    ,
    .N,
    by = high_rescue_direction
  ]
)

cat("\n===== HIGH-DOSE DIRECTIONAL RESCUE CHROMATIN TESTS =====\n")
print(
  high_direction_tests[
    order(FDR)
  ]
)

cat("\n===== SIGNIFICANT HIGH-DOSE RESCUE WITHIN ERG-DEPENDENT IK1-DOWN MODULE =====\n")
print(
  m94[
    ,
    .N,
    by = high_rescue_significance
  ]
)

cat("\n===== SIGNIFICANT HIGH-DOSE RESCUE CHROMATIN TESTS =====\n")
print(
  high_sig_tests[
    order(FDR)
  ]
)

cat("\n===== TOP MECHANISTIC CANDIDATES =====\n")
print(
  candidate_genes[
    1:min(25L, .N),
    c(
      list(
        gene_name = gene_name,
        IK1_log2FC = IK1_log2FC,
        ERG_log2FC = ERG_log2FC,
        rescue_high_log2FC =
          rescue_high_log2FC,
        rescue_high_padj =
          rescue_high_padj,
        chromatin_feature_count =
          chromatin_feature_count
      ),
      .SD
    ),
    .SDcols = feature_cols
  ]
)

cat("\n===== SELECTED LOCI =====\n")
print(
  selected[
    ,
    c(
      list(
        gene_name = gene_name,
        IK1_log2FC = IK1_log2FC,
        ERG_log2FC = ERG_log2FC,
        rescue_high_log2FC =
          rescue_high_log2FC,
        rescue_high_padj =
          rescue_high_padj,
        chromatin_feature_count =
          chromatin_feature_count
      ),
      .SD
    ),
    .SDcols = feature_cols
  ]
)

cat("\n12h chromatin architecture analysis complete.\n")
