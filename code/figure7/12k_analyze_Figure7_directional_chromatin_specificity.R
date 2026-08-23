#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

outdir <- "output/figure7/source_data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

rna_file <- file.path(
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
  file.exists(rna_file),
  file.exists(domain_gene_file),
  file.exists(domain_file)
)

rna <- fread(rna_file)
dg  <- fread(domain_gene_file)
dom <- fread(domain_file)

cat("===== RNA COLUMNS =====\n")
print(names(rna))

cat("\n===== DOMAIN COLUMNS =====\n")
print(names(dom))

stopifnot(
  all(c(
    "gene_name",
    "IK1_class",
    "ERG_class"
  ) %in% names(rna))
)

stopifnot(
  all(c(
    "gene",
    "domain_id"
  ) %in% names(dg))
)

## ------------------------------------------------------------
## Define transcriptional modules
## ------------------------------------------------------------

rna[
  ,
  module_direction := fifelse(
    IK1_class == "Down" &
      ERG_class == "Down",
    "Concordant_down",
    fifelse(
      IK1_class == "Up" &
        ERG_class == "Up",
      "Concordant_up",
      "Other"
    )
  )
]

cat("\n===== TRANSCRIPTIONAL MODULE COUNTS =====\n")
print(
  rna[
    ,
    .N,
    by = module_direction
  ][
    order(-N)
  ]
)

cat("\nIK1-down total:",
    rna[IK1_class == "Down", .N],
    "\n")

cat("IK1-up total:",
    rna[IK1_class == "Up", .N],
    "\n")

## ------------------------------------------------------------
## Helper for optional numeric columns
## ------------------------------------------------------------

numcol <- function(dt, nm) {
  if (nm %in% names(dt)) {
    as.numeric(dt[[nm]])
  } else {
    rep(0, nrow(dt))
  }
}

chrcol <- function(dt, nm) {
  if (nm %in% names(dt)) {
    as.character(dt[[nm]])
  } else {
    rep(NA_character_, nrow(dt))
  }
}

## ------------------------------------------------------------
## Domain feature definitions
## ------------------------------------------------------------

domain_features <- data.table(
  domain_id = dom$domain_id,

  loss_domain =
    chrcol(dom, "direction_class") == "Loss",

  gain_domain =
    chrcol(dom, "direction_class") == "Gain",

  mixed_domain =
    chrcol(dom, "direction_class") == "Mixed",

  H3K27ac_down =
    numcol(dom, "n_H3K27ac_down_rep") > 0,

  H3K27ac_up =
    numcol(dom, "n_H3K27ac_up_rep") > 0,

  IKAROS_CON =
    numcol(dom, "n_IKAROS_CON_specific_rep") > 0,

  IKAROS_IK1 =
    numcol(dom, "n_IKAROS_IK1_specific_rep") > 0,

  ERG_CON =
    numcol(dom, "n_ERG_CON_only_rep") > 0,

  ERG_IK1 =
    numcol(dom, "n_ERG_IK1_only_rep") > 0,

  joint_IKAROS_CON_ERG_CON =
    numcol(
      dom,
      "n_joint_IKAROS_CON_ERG_CON_rep"
    ) > 0,

  joint_IKAROS_CON_ERG_CON_H3K27ac_down =
    numcol(
      dom,
      "n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep"
    ) > 0
)

features <- setdiff(
  names(domain_features),
  "domain_id"
)

## ------------------------------------------------------------
## Gene -> domain mapping
## ------------------------------------------------------------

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

## Collapse to gene level:
## TRUE if gene occurs in >=1 differential domain carrying feature.

gene_features <- gene_domain[
  ,
  c(
    list(
      n_differential_domains =
        uniqueN(domain_id)
    ),
    lapply(
      .SD,
      function(v) {
        any(v %in% TRUE, na.rm = TRUE)
      }
    )
  ),
  by = gene_name,
  .SDcols = features
]

## ------------------------------------------------------------
## Merge chromatin annotations into RNA universe
## ------------------------------------------------------------

x <- merge(
  rna,
  gene_features,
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

## ------------------------------------------------------------
## Matched comparison groups
##
## DOWN:
##   concordant IK1-down + ERG-down
##       vs
##   other IK1-down
##
## UP:
##   concordant IK1-up + ERG-up
##       vs
##   other IK1-up
## ------------------------------------------------------------

x[
  ,
  down_group := fifelse(
    module_direction == "Concordant_down",
    "Concordant_down",
    fifelse(
      IK1_class == "Down",
      "Other_IK1_down",
      NA_character_
    )
  )
]

x[
  ,
  up_group := fifelse(
    module_direction == "Concordant_up",
    "Concordant_up",
    fifelse(
      IK1_class == "Up",
      "Other_IK1_up",
      NA_character_
    )
  )
]

## ------------------------------------------------------------
## Fisher helper
## OR > 1 = feature enriched in concordant module
## ------------------------------------------------------------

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
      c(module_label, background_label)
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
    c(a, b, c, d),
    nrow = 2,
    byrow = TRUE
  )

  ## Prespecified enrichment test
  ft <- fisher.test(
    tab,
    alternative = "greater"
  )

  ## Two-sided CI for plotting/reporting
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
      module_fraction / background_fraction,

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

## ------------------------------------------------------------
## DOWN module specificity
## ------------------------------------------------------------

down_tests <- rbindlist(
  lapply(
    features,
    function(f) {
      run_test(
        x,
        group_col = "down_group",
        module_label = "Concordant_down",
        background_label = "Other_IK1_down",
        feature = f,
        comparison =
          "Concordant_down_vs_other_IK1_down"
      )
    }
  )
)

down_tests[
  ,
  FDR :=
    p.adjust(
      pvalue,
      method = "BH"
    )
]

## ------------------------------------------------------------
## UP module reciprocal specificity
## ------------------------------------------------------------

up_tests <- rbindlist(
  lapply(
    features,
    function(f) {
      run_test(
        x,
        group_col = "up_group",
        module_label = "Concordant_up",
        background_label = "Other_IK1_up",
        feature = f,
        comparison =
          "Concordant_up_vs_other_IK1_up"
      )
    }
  )
)

up_tests[
  ,
  FDR :=
    p.adjust(
      pvalue,
      method = "BH"
    )
]

tests <- rbind(
  down_tests,
  up_tests
)

tests[
  ,
  FDR_global :=
    p.adjust(
      pvalue,
      method = "BH"
    )
]

## ------------------------------------------------------------
## Explicit directional-pair summary
##
## These are the biologically paired contrasts we care about.
## ------------------------------------------------------------

feature_pairs <- data.table(
  regulatory_axis = c(
    "Interaction domain",
    "Enhancer activity",
    "IKAROS occupancy",
    "ERG occupancy"
  ),

  expected_down_feature = c(
    "loss_domain",
    "H3K27ac_down",
    "IKAROS_CON",
    "ERG_CON"
  ),

  opposite_feature = c(
    "gain_domain",
    "H3K27ac_up",
    "IKAROS_IK1",
    "ERG_IK1"
  )
)

pair_rows <- list()

for (i in seq_len(nrow(feature_pairs))) {

  a <- down_tests[
    feature ==
      feature_pairs$expected_down_feature[i]
  ]

  b <- down_tests[
    feature ==
      feature_pairs$opposite_feature[i]
  ]

  pair_rows[[length(pair_rows) + 1L]] <-
    data.table(
      regulatory_axis =
        feature_pairs$regulatory_axis[i],

      expected_feature =
        feature_pairs$expected_down_feature[i],

      expected_OR =
        a$odds_ratio,

      expected_FDR =
        a$FDR,

      opposite_feature =
        feature_pairs$opposite_feature[i],

      opposite_OR =
        b$odds_ratio,

      opposite_FDR =
        b$FDR
    )
}

pair_summary <- rbindlist(
  pair_rows
)

## ------------------------------------------------------------
## Descriptive gene counts for each feature
## ------------------------------------------------------------

summaries <- list()

for (f in features) {

  summaries[[length(summaries) + 1L]] <-
    x[
      !is.na(down_group),
      .(
        feature = f,
        direction = "DOWN",
        group = down_group,
        N = .N,
        feature_N =
          sum(get(f)),
        feature_percent =
          100 * mean(get(f))
      ),
      by = down_group
    ][
      ,
      down_group := NULL
    ]

  summaries[[length(summaries) + 1L]] <-
    x[
      !is.na(up_group),
      .(
        feature = f,
        direction = "UP",
        group = up_group,
        N = .N,
        feature_N =
          sum(get(f)),
        feature_percent =
          100 * mean(get(f))
      ),
      by = up_group
    ][
      ,
      up_group := NULL
    ]
}

summary_dt <- rbindlist(
  summaries,
  fill = TRUE
)

## ------------------------------------------------------------
## Write outputs
## ------------------------------------------------------------

fwrite(
  tests,
  file.path(
    outdir,
    "Figure7_directional_chromatin_specificity_statistics.tsv"
  ),
  sep = "\t"
)

fwrite(
  pair_summary,
  file.path(
    outdir,
    "Figure7_directional_chromatin_specificity_paired_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    outdir,
    "Figure7_directional_chromatin_specificity_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  x,
  file.path(
    outdir,
    "Figure7_directional_chromatin_specificity_gene_universe.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Console
## ------------------------------------------------------------

cat("\n===== MATCHED GROUP COUNTS =====\n")

print(
  data.table(
    group = c(
      "Concordant_down",
      "Other_IK1_down",
      "Concordant_up",
      "Other_IK1_up"
    ),
    N = c(
      x[down_group == "Concordant_down", .N],
      x[down_group == "Other_IK1_down", .N],
      x[up_group == "Concordant_up", .N],
      x[up_group == "Other_IK1_up", .N]
    )
  )
)

cat("\n===== DOWN MODULE: ALL FEATURES =====\n")

print(
  down_tests[
    order(FDR)
  ]
)

cat("\n===== DOWN MODULE: EXPECTED VS OPPOSITE STATES =====\n")

print(
  pair_summary
)

cat("\n===== UP MODULE: RECIPROCAL TEST =====\n")

print(
  up_tests[
    order(FDR)
  ]
)

cat("\n12k directional chromatin specificity complete.\n")
