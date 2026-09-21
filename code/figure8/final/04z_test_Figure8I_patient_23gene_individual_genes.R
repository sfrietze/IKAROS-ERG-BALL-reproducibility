#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

counts_file <- "data/rna/patient_cohort/EGA_counts.txt.gz"
metadata_file <- paste0(
  "data/rna/patient_cohort/",
  "KimBCRABLdata_IKZF1status_subtype.csv"
)

signature_file <- paste0(
  "output/figure8/final/source_data/",
  "Figure8G_79gene_IK1_ERG_threeway_heatmap.tsv"
)

gene_map_file <- paste0(
  "output/figure8/source_data/",
  "Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
)

outfile <- paste0(
  "output/figure8/final/source_data/",
  "Figure8I_patient_23gene_individual_gene_tests.tsv"
)

counts <- fread(
  counts_file,
  skip = 1,
  check.names = FALSE
)

metadata <- fread(
  metadata_file
)

sig <- fread(
  signature_file
)

sig <- sig[
  mechanistic_class ==
    "IK1 down / ERG loss down / ERG rescue up"
]

if (nrow(sig) != 23L) {
  stop(
    "Expected 23 genes in IK1-down / ERG-loss-down / ERG-rescue-up class; found ",
    nrow(sig)
  )
}

gene_map <- fread(
  gene_map_file
)

required_count_columns <- c(
  "Geneid",
  "Chr",
  "Start",
  "End",
  "Strand",
  "Length"
)

sample_columns <- setdiff(
  names(counts),
  required_count_columns
)

sample_names <- sub(
  "_RNAseq\\.bam$",
  "",
  basename(sample_columns)
)

setnames(
  counts,
  sample_columns,
  sample_names
)

counts[
  ,
  gene_id := sub(
    "\\..*$",
    "",
    Geneid
  )
]

gene_map[
  ,
  gene_id := sub(
    "\\..*$",
    "",
    gene_id
  )
]

gene_map <- unique(
  gene_map[
    gene_name %chin% sig$gene_name,
    .(
      gene_name,
      gene_id
    )
  ]
)

gene_map <- gene_map[
  !duplicated(gene_name)
]

count_matrix <- as.matrix(
  counts[
    ,
    ..sample_names
  ]
)

storage.mode(
  count_matrix
) <- "numeric"

rownames(
  count_matrix
) <- counts$gene_id

library_sizes <- colSums(
  count_matrix,
  na.rm = TRUE
)

cpm_matrix <- sweep(
  count_matrix,
  2,
  library_sizes,
  "/"
) * 1e6

cohort <- metadata[
  `ikzf1 status` %chin% c(
    "1 copy loss",
    "WT"
  )
]

cohort[
  ,
  group := factor(
    fifelse(
      `ikzf1 status` == "1 copy loss",
      "IKZF1-del",
      "WT"
    ),
    levels = c(
      "IKZF1-del",
      "WT"
    )
  )
]

stopifnot(
  nrow(cohort) == 44L,
  cohort[group == "IKZF1-del", .N] == 33L,
  cohort[group == "WT", .N] == 11L
)

results <- rbindlist(
  lapply(
    sig$gene_name,
    function(g) {

      gid <- gene_map[
        gene_name == g,
        gene_id
      ]

      if (
        length(gid) != 1L ||
        !gid %chin% rownames(cpm_matrix)
      ) {
        return(
          data.table(
            gene_name = g,
            gene_id = ifelse(
              length(gid),
              gid[1],
              NA_character_
            ),
            n_IKZF1_del = NA_integer_,
            n_WT = NA_integer_,
            median_IKZF1_del = NA_real_,
            median_WT = NA_real_,
            log2_median_ratio = NA_real_,
            wilcox_p = NA_real_
          )
        )
      }

      d <- data.table(
        sample = cohort$sample,
        group = cohort$group,
        CPM = as.numeric(
          cpm_matrix[
            gid,
            cohort$sample
          ]
        )
      )

      wt <- wilcox.test(
        CPM ~ group,
        data = d,
        alternative = "two.sided",
        exact = FALSE
      )

      med_del <- median(
        d[
          group == "IKZF1-del",
          CPM
        ]
      )

      med_wt <- median(
        d[
          group == "WT",
          CPM
        ]
      )

      data.table(
        gene_name = g,
        gene_id = gid,
        n_IKZF1_del = d[
          group == "IKZF1-del",
          .N
        ],
        n_WT = d[
          group == "WT",
          .N
        ],
        median_IKZF1_del = med_del,
        median_WT = med_wt,
        log2_median_ratio = log2(
          (med_del + 0.1) /
          (med_wt + 0.1)
        ),
        wilcox_p = wt$p.value
      )
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

results[
  ,
  padj_BH := p.adjust(
    wilcox_p,
    method = "BH"
  )
]

results <- merge(
  results,
  sig[
    ,
    .(
      gene_name,
      IK1_log2FC,
      ERG_log2FC,
      rescue_high_log2FC
    )
  ],
  by = "gene_name",
  all.x = TRUE
)

setorder(
  results,
  wilcox_p
)

fwrite(
  results,
  outfile,
  sep = "\t"
)

cat("\n===== 23-GENE PATIENT COHORT TESTS =====\n\n")

print(
  results[
    ,
    .(
      gene_name,
      median_IKZF1_del,
      median_WT,
      log2_median_ratio,
      wilcox_p,
      padj_BH
    )
  ],
  row.names = FALSE
)

cat(
  "\nBH FDR < 0.05: ",
  sum(
    results$padj_BH < 0.05,
    na.rm = TRUE
  ),
  "\n",
  sep = ""
)

cat("\n===== TOP BH-SIGNIFICANT GENES =====\n")

print(
  results[
    padj_BH < 0.05
  ][
    ,
    .(
      gene_name,
      median_IKZF1_del,
      median_WT,
      log2_median_ratio,
      wilcox_p,
      padj_BH
    )
  ],
  row.names = FALSE
)

cat(
  "\nWrote: ",
  outfile,
  "\n",
  sep = ""
)
