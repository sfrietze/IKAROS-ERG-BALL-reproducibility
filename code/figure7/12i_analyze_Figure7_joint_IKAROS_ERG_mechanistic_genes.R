suppressPackageStartupMessages({
  library(data.table)
})

# ============================================================
# 12i
# Define and characterize the core ERG-dependent IK1-down
# genes associated with joint IKAROS-CON + ERG-CON domains.
#
# Starting population:
#   IK1-down genes
#
# Core transcriptional module:
#   significant IK1-down
#   AND significant ERG-CRISPRi-down
#
# Chromatin subset:
#   gene lies in a domain containing replicate-supported
#   joint IKAROS-CON + ERG-CON regulatory architecture.
#
# Questions:
#   1. Which genes constitute this 13-gene mechanistic subset?
#   2. Which also lie in H3K27ac-down / interaction-loss domains?
#   3. Which respond positively/significantly to ERG rescue?
#   4. Which loci have the strongest convergence of evidence?
# ============================================================

outdir <- "output/figure7/source_data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

rescue_file <- file.path(
  outdir,
  "Figure7_ERG_rescue_ERG_dependent_IK1_down_genes.tsv"
)

domain_gene_file <- file.path(
  outdir,
  "Figure7_domain_gene_IK1_ERG_CRISPRi_RNA_integration.tsv.gz"
)

domain_file <- file.path(
  outdir,
  "Figure7_domain_level_IKAROS_ERG_H3K27ac_RNA_integration.tsv.gz"
)

for (f in c(rescue_file, domain_gene_file, domain_file)) {
  if (!file.exists(f)) {
    stop("Missing required input: ", f)
  }
}

rescue <- fread(rescue_file)
dg <- fread(domain_gene_file)
domains <- fread(domain_file)

cat("===== INPUT COUNTS =====\n")
cat("Rescue table:", nrow(rescue), "\n")
cat("Domain-gene table:", nrow(dg), "\n")
cat("Domain table:", nrow(domains), "\n")

# ------------------------------------------------------------
# Standardize gene names
# ------------------------------------------------------------

if (!"gene_name" %in% names(rescue)) {
  stop("rescue table lacks gene_name")
}

if (!"gene" %in% names(dg)) {
  stop("domain-gene table lacks gene")
}

rescue[, gene_name := as.character(gene_name)]
dg[, gene_name := as.character(gene)]

# ------------------------------------------------------------
# Define the 94-gene ERG-dependent IK1-down module
# ------------------------------------------------------------

module94 <- copy(rescue)

cat("\n===== ERG-DEPENDENT IK1-DOWN MODULE =====\n")
cat(nrow(module94), "genes\n")

if (nrow(module94) != 94L) {
  warning(
    "Expected 94 ERG-dependent IK1-down genes from 12g/12h; found ",
    nrow(module94)
  )
}

# ------------------------------------------------------------
# Domain-level chromatin annotations
# ------------------------------------------------------------

domain_ann <- domains[, .(
  domain_id,
  chr,
  domain_start,
  domain_end,
  direction_class,
  n_loops,
  n_loss,
  n_gain,
  min_FDR,
  median_logFC,

  n_anchors_rep,
  n_H3K27ac_down_rep,
  n_H3K27ac_up_rep,

  n_IKAROS_CON_specific_rep,
  n_IKAROS_IK1_specific_rep,
  n_IKAROS_shared_rep,

  n_ERG_CON_only_rep,
  n_ERG_shared_rep,
  n_ERG_IK1_only_rep,

  n_joint_IKAROS_CON_ERG_CON_rep,
  n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep
)]

# ------------------------------------------------------------
# Map module genes to domains
#
# A gene can theoretically occur in >1 domain. Keep the
# gene-domain relationship first rather than collapsing early.
# ------------------------------------------------------------

module_domains <- merge(
  dg[
    gene_name %in% module94$gene_name,
    .(
      gene_name,
      domain_id,
      IK1_log2FC_domain = IK1_log2FC,
      IK1_padj_domain = IK1_padj,
      ERG_CRISPRi_log2FC_domain = ERG_CRISPRi_log2FC,
      ERG_CRISPRi_padj_domain = ERG_CRISPRi_padj
    )
  ],
  domain_ann,
  by = "domain_id",
  all.x = TRUE
)

# Attach rescue values from the definitive rescue/module table.
module_domains <- merge(
  module_domains,
  module94[, .(
    gene_name,
    IK1_log2FC,
    IK1_padj,
    ERG_log2FC,
    ERG_padj,
    rescue_low_log2FC,
    rescue_low_padj,
    rescue_high_log2FC,
    rescue_high_padj
  )],
  by = "gene_name",
  all.x = TRUE
)

# ------------------------------------------------------------
# Explicit mechanistic flags
# ------------------------------------------------------------

module_domains[
  ,
  loss_domain :=
    !is.na(direction_class) &
    direction_class == "Loss"
]

module_domains[
  ,
  H3K27ac_down_domain :=
    !is.na(n_H3K27ac_down_rep) &
    n_H3K27ac_down_rep > 0
]

module_domains[
  ,
  IKAROS_CON_domain :=
    !is.na(n_IKAROS_CON_specific_rep) &
    n_IKAROS_CON_specific_rep > 0
]

module_domains[
  ,
  ERG_CON_domain :=
    !is.na(n_ERG_CON_only_rep) &
    n_ERG_CON_only_rep > 0
]

module_domains[
  ,
  joint_IKAROS_ERG_domain :=
    !is.na(n_joint_IKAROS_CON_ERG_CON_rep) &
    n_joint_IKAROS_CON_ERG_CON_rep > 0
]

module_domains[
  ,
  joint_IKAROS_ERG_H3K27ac_down_domain :=
    !is.na(n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep) &
    n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep > 0
]

module_domains[
  ,
  rescue_high_positive :=
    !is.na(rescue_high_log2FC) &
    rescue_high_log2FC > 0
]

module_domains[
  ,
  rescue_high_significant_positive :=
    !is.na(rescue_high_log2FC) &
    !is.na(rescue_high_padj) &
    rescue_high_log2FC > 0 &
    rescue_high_padj < 0.05
]

module_domains[
  ,
  rescue_low_positive :=
    !is.na(rescue_low_log2FC) &
    rescue_low_log2FC > 0
]

module_domains[
  ,
  rescue_low_significant_positive :=
    !is.na(rescue_low_log2FC) &
    !is.na(rescue_low_padj) &
    rescue_low_log2FC > 0 &
    rescue_low_padj < 0.05
]

# ------------------------------------------------------------
# The core 12i subset:
# ERG-dependent IK1-down genes in a joint IKAROS/ERG domain
# ------------------------------------------------------------

core <- module_domains[
  joint_IKAROS_ERG_domain == TRUE
]

cat("\n===== CORE JOINT IKAROS + ERG GENE-DOMAIN ROWS =====\n")
cat(nrow(core), "gene-domain rows\n")
cat(uniqueN(core$gene_name), "unique genes\n")

# 12h predicted 13 unique genes.
if (uniqueN(core$gene_name) != 13L) {
  warning(
    "12h predicted 13 genes with joint IKAROS+ERG domains; found ",
    uniqueN(core$gene_name),
    ". Check whether any gene maps to multiple domains."
  )
}

# ------------------------------------------------------------
# Collapse to one row per gene.
#
# If a gene maps to multiple domains, prioritize:
#   joint IKAROS+ERG+H3K27ac-down
#   then Loss domain
#   then strongest domain FDR
# ------------------------------------------------------------

setorder(
  core,
  gene_name,
  -joint_IKAROS_ERG_H3K27ac_down_domain,
  -loss_domain,
  min_FDR
)

core_gene <- core[, .SD[1], by = gene_name]

# ------------------------------------------------------------
# Evidence score
#
# This is descriptive/ranking only, not a statistical score.
# One point for each independent mechanistic observation.
# ------------------------------------------------------------

core_gene[
  ,
  evidence_score :=
    as.integer(loss_domain) +
    as.integer(H3K27ac_down_domain) +
    as.integer(IKAROS_CON_domain) +
    as.integer(ERG_CON_domain) +
    as.integer(joint_IKAROS_ERG_domain) +
    as.integer(joint_IKAROS_ERG_H3K27ac_down_domain) +
    as.integer(rescue_high_positive) +
    as.integer(rescue_high_significant_positive)
]

# ------------------------------------------------------------
# Rescue classification
# ------------------------------------------------------------

core_gene[
  ,
  rescue_class := fifelse(
    rescue_high_significant_positive,
    "Significant_positive",
    fifelse(
      rescue_high_positive,
      "Positive_not_significant",
      "Not_positive"
    )
  )
]

# ------------------------------------------------------------
# Rank:
#   1. significant positive rescue
#   2. positive rescue
#   3. full joint + H3K27ac-down architecture
#   4. evidence score
#   5. rescue magnitude
# ------------------------------------------------------------

setorder(
  core_gene,
  -rescue_high_significant_positive,
  -rescue_high_positive,
  -joint_IKAROS_ERG_H3K27ac_down_domain,
  -evidence_score,
  -rescue_high_log2FC
)

core_gene[, mechanistic_rank := seq_len(.N)]

# ------------------------------------------------------------
# Compact publication-oriented table
# ------------------------------------------------------------

core_out <- core_gene[, .(
  mechanistic_rank,
  gene_name,

  IK1_log2FC,
  IK1_padj,

  ERG_log2FC,
  ERG_padj,

  rescue_low_log2FC,
  rescue_low_padj,

  rescue_high_log2FC,
  rescue_high_padj,
  rescue_class,

  domain_id,
  chr,
  domain_start,
  domain_end,
  direction_class,
  n_loops,
  n_loss,
  median_logFC,
  min_FDR,

  n_H3K27ac_down_rep,
  n_IKAROS_CON_specific_rep,
  n_ERG_CON_only_rep,
  n_joint_IKAROS_CON_ERG_CON_rep,
  n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep,

  loss_domain,
  H3K27ac_down_domain,
  IKAROS_CON_domain,
  ERG_CON_domain,
  joint_IKAROS_ERG_domain,
  joint_IKAROS_ERG_H3K27ac_down_domain,

  evidence_score
)]

# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

summary_dt <- data.table(
  category = c(
    "Core joint IKAROS+ERG genes",
    "Also H3K27ac-down",
    "Also joint IKAROS+ERG+H3K27ac-down",
    "High-dose rescue positive",
    "High-dose rescue significant positive"
  ),
  N = c(
    nrow(core_out),
    sum(core_out$H3K27ac_down_domain),
    sum(core_out$joint_IKAROS_ERG_H3K27ac_down_domain),
    sum(core_out$rescue_high_log2FC > 0, na.rm = TRUE),
    sum(
      core_out$rescue_high_log2FC > 0 &
      core_out$rescue_high_padj < 0.05,
      na.rm = TRUE
    )
  )
)

summary_dt[
  ,
  percent := 100 * N / nrow(core_out)
]

# ------------------------------------------------------------
# Selected known loci for context
# ------------------------------------------------------------

selected_genes <- c(
  "ITGA6",
  "CD34",
  "IL6R",
  "INPP4B",
  "CSF1R",
  "IL7R",
  "ERG"
)

selected <- core_out[
  gene_name %in% selected_genes
]

# Also report which selected genes are NOT in the core set.
selected_status <- data.table(
  gene_name = selected_genes
)

selected_status[
  ,
  in_joint_IKAROS_ERG_core :=
    gene_name %in% core_out$gene_name
]

selected_status <- merge(
  selected_status,
  module94[, .(
    gene_name,
    IK1_log2FC,
    ERG_log2FC,
    rescue_high_log2FC,
    rescue_high_padj
  )],
  by = "gene_name",
  all.x = TRUE
)

# ------------------------------------------------------------
# Write source data
# ------------------------------------------------------------

fwrite(
  core_out,
  file.path(
    outdir,
    "Figure7_joint_IKAROS_ERG_ERGdependent_IK1down_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    outdir,
    "Figure7_joint_IKAROS_ERG_ERGdependent_IK1down_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  selected_status,
  file.path(
    outdir,
    "Figure7_selected_gene_joint_IKAROS_ERG_status.tsv"
  ),
  sep = "\t"
)

# Preserve all gene-domain mappings too.
fwrite(
  core,
  file.path(
    outdir,
    "Figure7_joint_IKAROS_ERG_ERGdependent_IK1down_gene_domain_instances.tsv.gz"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# Console output
# ------------------------------------------------------------

cat("\n===== 12i SUMMARY =====\n")
print(summary_dt)

cat("\n===== CORE MECHANISTIC GENES =====\n")
print(
  core_out[, .(
    mechanistic_rank,
    gene_name,
    IK1_log2FC,
    ERG_log2FC,
    rescue_high_log2FC,
    rescue_high_padj,
    rescue_class,
    domain_id,
    direction_class,
    n_H3K27ac_down_rep,
    n_IKAROS_CON_specific_rep,
    n_ERG_CON_only_rep,
    n_joint_IKAROS_CON_ERG_CON_rep,
    n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep,
    evidence_score
  )]
)

cat("\n===== FULL-ARCHITECTURE GENES =====\n")
print(
  core_out[
    joint_IKAROS_ERG_H3K27ac_down_domain == TRUE,
    .(
      mechanistic_rank,
      gene_name,
      IK1_log2FC,
      ERG_log2FC,
      rescue_high_log2FC,
      rescue_high_padj,
      rescue_class,
      domain_id,
      n_loops,
      n_loss,
      median_logFC,
      n_H3K27ac_down_rep,
      n_IKAROS_CON_specific_rep,
      n_ERG_CON_only_rep,
      n_joint_IKAROS_CON_ERG_CON_H3K27ac_down_rep
    )
  ]
)

cat("\n===== SELECTED GENE STATUS =====\n")
print(selected_status)

cat("\n===== SELECTED GENES THAT ARE IN CORE =====\n")
print(selected)

cat(
  "\n12i joint IKAROS/ERG mechanistic gene analysis complete.\n"
)
