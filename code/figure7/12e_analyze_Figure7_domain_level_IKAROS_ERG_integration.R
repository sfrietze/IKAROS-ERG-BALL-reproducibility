#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

anchor_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_differential_anchors_replicate_supported_ERG.tsv.gz"
)

domain_file <- paste0(
  "output/figure6/source_data/",
  "Figure6_differential_interaction_regions_final.tsv"
)

ik1_rna_file <- paste0(
  "output/figure6/final/source_data/",
  "Figure6C_RNA_differential_loop_MA.tsv"
)

erg_rna_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_CRISPRi_ChIP_gene_integration.tsv.gz"
)

out_dir <- "output/figure7/source_data"

stopifnot(
  file.exists(anchor_file),
  file.exists(domain_file),
  file.exists(ik1_rna_file),
  file.exists(erg_rna_file)
)

anchors <- fread(anchor_file)
domains <- fread(domain_file)
ik1 <- fread(ik1_rna_file)
erg <- fread(erg_rna_file)

stopifnot(
  all(c(
    "domain_id",
    "anchor",
    "H3K27ac_down",
    "H3K27ac_up",
    "IKAROS_CON_specific",
    "IKAROS_IK1_specific",
    "IKAROS_shared",
    "ERG_replicate_state"
  ) %in% names(anchors))
)

stopifnot(
  all(c(
    "domain_id",
    "chr",
    "domain_start",
    "domain_end",
    "n_loops",
    "n_loss",
    "n_gain",
    "min_FDR",
    "median_logFC",
    "direction_class",
    "genes_inside"
  ) %in% names(domains))
)

stopifnot(
  all(c(
    "gene",
    "log2FC_deg",
    "padj"
  ) %in% names(ik1))
)

stopifnot(
  all(c(
    "gene_name",
    "contrast",
    "log2FoldChange",
    "padj",
    "significant"
  ) %in% names(erg))
)

anchors[
  ,
  IKAROS_state := fifelse(
    IKAROS_CON_specific,
    "CON_specific",
    fifelse(
      IKAROS_IK1_specific,
      "IK1_specific",
      fifelse(
        IKAROS_shared,
        "Shared",
        "None"
      )
    )
  )
]

anchors[
  ,
  H3K27ac_state := fifelse(
    H3K27ac_down,
    "Down",
    fifelse(
      H3K27ac_up,
      "Up",
      "Neither"
    )
  )
]

anchors[
  ,
  ERG_CON_only :=
    ERG_replicate_state == "CON_only"
]

anchors[
  ,
  joint_IKAROS_CON_ERG_CON :=
    IKAROS_state == "CON_specific" &
    ERG_replicate_state == "CON_only"
]

anchors[
  ,
  joint_IKAROS_CON_ERG_CON_H3K27ac_down :=
    H3K27ac_down &
    IKAROS_state == "CON_specific" &
    ERG_replicate_state == "CON_only"
]

anchor_summary <- anchors[
  ,
  .(
    n_anchors_rep = uniqueN(anchor),

    n_H3K27ac_down_rep =
      sum(H3K27ac_down, na.rm = TRUE),

    n_H3K27ac_up_rep =
      sum(H3K27ac_up, na.rm = TRUE),

    n_IKAROS_CON_specific_rep =
      sum(
        IKAROS_state == "CON_specific",
        na.rm = TRUE
      ),

    n_IKAROS_IK1_specific_rep =
      sum(
        IKAROS_state == "IK1_specific",
        na.rm = TRUE
      ),

    n_IKAROS_shared_rep =
      sum(
        IKAROS_state == "Shared",
        na.rm = TRUE
      ),

    n_ERG_CON_only_rep =
      sum(
        ERG_replicate_state == "CON_only",
        na.rm = TRUE
      ),

    n_ERG_shared_rep =
      sum(
        ERG_replicate_state == "Shared",
        na.rm = TRUE
      ),

    n_ERG_IK1_only_rep =
      sum(
        ERG_replicate_state == "IK1_only",
        na.rm = TRUE
      ),

    n_joint_IKAROS_CON_ERG_CON_rep =
      sum(
        joint_IKAROS_CON_ERG_CON,
        na.rm = TRUE
      ),

    n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep =
      sum(
        joint_IKAROS_CON_ERG_CON_H3K27ac_down,
        na.rm = TRUE
      )
  ),
  by = domain_id
]

fraction_cols <- c(
  "n_H3K27ac_down_rep",
  "n_H3K27ac_up_rep",
  "n_IKAROS_CON_specific_rep",
  "n_IKAROS_IK1_specific_rep",
  "n_IKAROS_shared_rep",
  "n_ERG_CON_only_rep",
  "n_ERG_shared_rep",
  "n_ERG_IK1_only_rep",
  "n_joint_IKAROS_CON_ERG_CON_rep",
  "n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep"
)

for (cc in fraction_cols) {
  new_col <- sub(
    "^n_",
    "frac_",
    cc
  )

  anchor_summary[
    ,
    (new_col) := get(cc) / n_anchors_rep
  ]
}

domain_dt <- merge(
  domains,
  anchor_summary,
  by = "domain_id",
  all.x = TRUE
)

count_cols <- grep(
  "_rep$",
  names(domain_dt),
  value = TRUE
)

count_cols <- count_cols[
  grepl("^n_", count_cols)
]

for (cc in count_cols) {
  set(
    domain_dt,
    i = which(is.na(domain_dt[[cc]])),
    j = cc,
    value = 0L
  )
}

frac_cols <- grep(
  "^frac_",
  names(domain_dt),
  value = TRUE
)

for (cc in frac_cols) {
  set(
    domain_dt,
    i = which(is.na(domain_dt[[cc]])),
    j = cc,
    value = 0
  )
}

domain_dt[
  ,
  has_joint_anchor :=
    n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep > 0
]

domain_dt[
  ,
  has_ERG_CON_only_anchor :=
    n_ERG_CON_only_rep > 0
]

domain_dt[
  ,
  has_H3K27ac_down_anchor :=
    n_H3K27ac_down_rep > 0
]

gene_domain <- domain_dt[
  !is.na(genes_inside) &
    genes_inside != "",
  .(
    gene = trimws(
      unlist(
        strsplit(
          genes_inside,
          ",",
          fixed = TRUE
        )
      )
    )
  ),
  by = .(
    domain_id,
    chr,
    domain_start,
    domain_end,
    direction_class
  )
]

gene_domain <- unique(
  gene_domain[
    !is.na(gene) &
      gene != ""
  ]
)

ik1_gene <- unique(
  ik1[
    ,
    .(
      gene,
      IK1_log2FC = log2FC_deg,
      IK1_padj = padj
    )
  ],
  by = "gene"
)

ik1_gene[
  ,
  IK1_significant :=
    !is.na(IK1_padj) &
    IK1_padj < 0.05 &
    abs(IK1_log2FC) > 1
]

ik1_gene[
  ,
  IK1_direction := fifelse(
    IK1_significant &
      IK1_log2FC > 0,
    "Up",
    fifelse(
      IK1_significant &
        IK1_log2FC < 0,
      "Down",
      "Not_significant"
    )
  )
]

erg_gene <- unique(
  erg[
    contrast == "ERG_g1_g2_vs_NT1_NT2",
    .(
      gene = gene_name,
      ERG_CRISPRi_log2FC = log2FoldChange,
      ERG_CRISPRi_padj = padj,
      ERG_CRISPRi_significant = significant
    )
  ],
  by = "gene"
)

erg_gene[
  ,
  ERG_CRISPRi_direction := fifelse(
    ERG_CRISPRi_significant &
      ERG_CRISPRi_log2FC > 0,
    "Up",
    fifelse(
      ERG_CRISPRi_significant &
        ERG_CRISPRi_log2FC < 0,
      "Down",
      "Not_significant"
    )
  )
]

gene_domain <- merge(
  gene_domain,
  ik1_gene,
  by = "gene",
  all.x = TRUE
)

gene_domain <- merge(
  gene_domain,
  erg_gene,
  by = "gene",
  all.x = TRUE
)

gene_domain[
  ,
  both_down :=
    IK1_direction == "Down" &
    ERG_CRISPRi_direction == "Down"
]

gene_domain[
  ,
  concordant_sign :=
    !is.na(IK1_log2FC) &
    !is.na(ERG_CRISPRi_log2FC) &
    sign(IK1_log2FC) ==
      sign(ERG_CRISPRi_log2FC)
]

rna_domain_summary <- gene_domain[
  ,
  .(
    n_genes_with_RNA =
      sum(
        !is.na(IK1_log2FC) |
        !is.na(ERG_CRISPRi_log2FC)
      ),

    n_IK1_DEG =
      sum(
        IK1_significant,
        na.rm = TRUE
      ),

    n_IK1_down =
      sum(
        IK1_direction == "Down",
        na.rm = TRUE
      ),

    n_IK1_up =
      sum(
        IK1_direction == "Up",
        na.rm = TRUE
      ),

    n_ERG_CRISPRi_DEG =
      sum(
        ERG_CRISPRi_significant,
        na.rm = TRUE
      ),

    n_ERG_CRISPRi_down =
      sum(
        ERG_CRISPRi_direction == "Down",
        na.rm = TRUE
      ),

    n_ERG_CRISPRi_up =
      sum(
        ERG_CRISPRi_direction == "Up",
        na.rm = TRUE
      ),

    n_both_down =
      sum(
        both_down,
        na.rm = TRUE
      ),

    genes_IK1_down = paste(
      sort(
        unique(
          gene[
            IK1_direction == "Down"
          ]
        )
      ),
      collapse = ";"
    ),

    genes_ERG_CRISPRi_down = paste(
      sort(
        unique(
          gene[
            ERG_CRISPRi_direction == "Down"
          ]
        )
      ),
      collapse = ";"
    ),

    genes_both_down = paste(
      sort(
        unique(
          gene[
            both_down == TRUE
          ]
        )
      ),
      collapse = ";"
    )
  ),
  by = domain_id
]

domain_dt <- merge(
  domain_dt,
  rna_domain_summary,
  by = "domain_id",
  all.x = TRUE
)

rna_count_cols <- c(
  "n_genes_with_RNA",
  "n_IK1_DEG",
  "n_IK1_down",
  "n_IK1_up",
  "n_ERG_CRISPRi_DEG",
  "n_ERG_CRISPRi_down",
  "n_ERG_CRISPRi_up",
  "n_both_down"
)

for (cc in rna_count_cols) {
  set(
    domain_dt,
    i = which(is.na(domain_dt[[cc]])),
    j = cc,
    value = 0L
  )
}

domain_dt[
  ,
  has_IK1_down :=
    n_IK1_down > 0
]

domain_dt[
  ,
  has_ERG_CRISPRi_down :=
    n_ERG_CRISPRi_down > 0
]

domain_dt[
  ,
  has_both_down :=
    n_both_down > 0
]

setorder(
  domain_dt,
  -n_loops,
  min_FDR
)

fwrite(
  domain_dt,
  file.path(
    out_dir,
    "Figure7_domain_level_IKAROS_ERG_H3K27ac_RNA_integration.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  gene_domain,
  file.path(
    out_dir,
    "Figure7_domain_gene_IK1_ERG_CRISPRi_RNA_integration.tsv.gz"
  ),
  sep = "\t"
)

run_binary_test <- function(
  dt,
  group_col,
  feature_col,
  group_yes,
  group_no,
  label
) {

  g <- dt[[group_col]]
  f <- dt[[feature_col]]

  a <- sum(
    g == group_yes &
    f,
    na.rm = TRUE
  )

  b <- sum(
    g == group_yes &
    !f,
    na.rm = TRUE
  )

  c <- sum(
    g == group_no &
    f,
    na.rm = TRUE
  )

  d <- sum(
    g == group_no &
    !f,
    na.rm = TRUE
  )

  tab <- matrix(
    c(
      a,
      b,
      c,
      d
    ),
    nrow = 2,
    byrow = TRUE
  )

  ft <- fisher.test(
    tab,
    alternative = "greater"
  )

  data.table(
    comparison = label,
    group1 = group_yes,
    group2 = group_no,
    group1_feature = a,
    group1_no_feature = b,
    group2_feature = c,
    group2_no_feature = d,
    group1_fraction =
      a / (a + b),
    group2_fraction =
      c / (c + d),
    odds_ratio = unname(
      ft$estimate
    ),
    conf_low = ft$conf.int[1],
    conf_high = ft$conf.int[2],
    pvalue = ft$p.value
  )
}

tests <- list()

loss_gain <- domain_dt[
  direction_class %in% c(
    "Loss",
    "Gain"
  )
]

tests[[1]] <- run_binary_test(
  loss_gain,
  "direction_class",
  "has_joint_anchor",
  "Loss",
  "Gain",
  "Loss_vs_Gain_for_joint_anchor"
)

loss_domains <- domain_dt[
  direction_class == "Loss"
]

loss_domains[
  ,
  IK1_down_status := fifelse(
    has_IK1_down,
    "IK1_down",
    "No_IK1_down"
  )
]

tests[[2]] <- run_binary_test(
  loss_domains,
  "IK1_down_status",
  "has_joint_anchor",
  "IK1_down",
  "No_IK1_down",
  "Loss_domains_IK1_down_vs_other_for_joint_anchor"
)

loss_domains[
  ,
  ERG_down_status := fifelse(
    has_ERG_CRISPRi_down,
    "ERG_CRISPRi_down",
    "No_ERG_CRISPRi_down"
  )
]

tests[[3]] <- run_binary_test(
  loss_domains,
  "ERG_down_status",
  "has_joint_anchor",
  "ERG_CRISPRi_down",
  "No_ERG_CRISPRi_down",
  "Loss_domains_ERG_CRISPRi_down_vs_other_for_joint_anchor"
)

loss_domains[
  ,
  both_down_status := fifelse(
    has_both_down,
    "Both_down",
    "No_both_down"
  )
]

tests[[4]] <- run_binary_test(
  loss_domains,
  "both_down_status",
  "has_joint_anchor",
  "Both_down",
  "No_both_down",
  "Loss_domains_both_down_vs_other_for_joint_anchor"
)

test_dt <- rbindlist(
  tests,
  fill = TRUE
)

test_dt[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

fwrite(
  test_dt,
  file.path(
    out_dir,
    "Figure7_domain_level_joint_anchor_enrichment_statistics.tsv"
  ),
  sep = "\t"
)

summary_dt <- domain_dt[
  ,
  .(
    n_domains = .N,
    n_with_joint_anchor =
      sum(has_joint_anchor),
    n_with_IK1_down =
      sum(has_IK1_down),
    n_with_ERG_CRISPRi_down =
      sum(has_ERG_CRISPRi_down),
    n_with_both_down =
      sum(has_both_down)
  ),
  by = direction_class
]

fwrite(
  summary_dt,
  file.path(
    out_dir,
    "Figure7_domain_level_integration_summary.tsv"
  ),
  sep = "\t"
)

cat("\n===== DOMAIN SUMMARY =====\n")
print(
  summary_dt[
    order(direction_class)
  ]
)

cat("\n===== DOMAIN-LEVEL TESTS =====\n")
print(test_dt)

cat("\n===== LOSS DOMAINS WITH JOINT ANCHOR + BOTH-DOWN GENE =====\n")

print(
  domain_dt[
    direction_class == "Loss" &
    has_joint_anchor &
    has_both_down,
    .(
      domain_id,
      chr,
      domain_start,
      domain_end,
      n_loops,
      n_loss,
      median_logFC,
      min_FDR,
      n_anchors_rep,
      n_H3K27ac_down_rep,
      n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep,
      genes_both_down
    )
  ][
    order(
      -n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep,
      -n_loops,
      min_FDR
    )
  ]
)

cat("\n===== ITGA6 DOMAIN 585 =====\n")

print(
  domain_dt[
    domain_id == 585,
    .(
      domain_id,
      chr,
      domain_start,
      domain_end,
      n_loops,
      n_loss,
      n_gain,
      median_logFC,
      min_FDR,
      n_anchors_rep,
      n_H3K27ac_down_rep,
      n_IKAROS_CON_specific_rep,
      n_ERG_CON_only_rep,
      n_joint_IKAROS_CON_ERG_CON_rep,
      n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep,
      genes_IK1_down,
      genes_ERG_CRISPRi_down,
      genes_both_down
    )
  ]
)

cat("\nDomain-level integration complete.\n")
