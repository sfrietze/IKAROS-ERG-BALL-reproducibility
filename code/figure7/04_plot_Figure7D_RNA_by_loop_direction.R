#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(ggpubr)
})

project_dir <- normalizePath(".", mustWork = TRUE)

data_dir <- file.path(
  project_dir,
  "data",
  "figure7"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure7"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  source_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

diff_dt <- readRDS(
  file.path(
    data_dir,
    "Figure7B_HiChIP_differential_loops.rds"
  )
) |>
  as.data.table()

diff_dt[
  ,
  distance := abs(start2 - start1)
]

diff_dt <- diff_dt[
  PValue < 0.01 &
    distance >= 5e4
]

diff_dt[
  ,
  loop_id := paste(
    chr1,
    start1,
    end1,
    chr2,
    start2,
    end2,
    sep = "*"
  )
]

anchors_gr <- c(
  GRanges(
    seqnames = diff_dt$chr1,
    ranges = IRanges(
      start = diff_dt$start1,
      end = diff_dt$end1
    ),
    loop_id = diff_dt$loop_id
  ),
  GRanges(
    seqnames = diff_dt$chr2,
    ranges = IRanges(
      start = diff_dt$start2,
      end = diff_dt$end2
    ),
    loop_id = diff_dt$loop_id
  )
)

promoters_gr <- readRDS(
  file.path(
    data_dir,
    "Figure7C_promoters_1kb.rds"
  )
)

hits <- findOverlaps(
  anchors_gr,
  promoters_gr,
  ignore.strand = TRUE
)

loop_gene_map <- data.table(
  loop_id = anchors_gr$loop_id[
    queryHits(hits)
  ],
  gene = promoters_gr$gene_name[
    subjectHits(hits)
  ]
)

loop_gene_map <- unique(
  loop_gene_map
)

diff_dt[
  ,
  val_ik1 :=
    IK1_rep1_RawCC +
    IK1_rep2_RawCC
]

diff_dt[
  ,
  val_ctrl :=
    CTRL_rep1_RawCC +
    CTRL_rep2_RawCC
]

diff_dt_filt <- merge(
  loop_gene_map,
  diff_dt,
  by = "loop_id"
)

gene_dt <- diff_dt_filt[
  ,
  .(
    ik1_sum = sum(
      val_ik1,
      na.rm = TRUE
    ),
    ctrl_sum = sum(
      val_ctrl,
      na.rm = TRUE
    )
  ),
  by = gene
]

gene_dt <- gene_dt[
  ik1_sum + ctrl_sum > 0
]

gene_dt[
  ,
  log2_fc := log2(
    (ik1_sum + 1e-6) /
      (ctrl_sum + 1e-6)
  )
]

gene_dt[
  ,
  loop_status := fifelse(
    log2_fc > 1,
    "Up",
    fifelse(
      log2_fc < -1,
      "Down",
      "ND"
    )
  )
]

rna_df <- fread(
  file.path(
    data_dir,
    "Figure7C_MXP5_DESeq2_results.csv"
  )
)

setnames(
  rna_df,
  "Gene",
  "gene"
)

rna_df[
  ,
  log2FC_deg := log2FoldChange
]

deg_summary <- merge(
  gene_dt[
    ,
    .(
      gene,
      loop_status
    )
  ],
  rna_df[
    ,
    .(
      gene,
      log2FC_deg,
      padj
    )
  ],
  by = "gene"
)

deg_summary <- deg_summary[
  !is.na(padj) &
    padj < 0.05 &
    abs(log2FC_deg) > 1
]

all_deg_genes <- unique(
  rna_df[
    padj < 0.05 &
      abs(log2FC_deg) > 1,
    gene
  ]
)

sig_loop_genes <- unique(
  deg_summary$gene
)

ns_genes <- setdiff(
  all_deg_genes,
  sig_loop_genes
)

ns_summary <- rna_df[
  gene %in% ns_genes &
    padj < 0.05 &
    abs(log2FC_deg) > 1,
  .(
    gene,
    log2FC_deg
  )
]

ns_summary[
  ,
  loop_status := "NS"
]

deg_summary_all <- rbind(
  deg_summary[
    ,
    .(
      gene,
      log2FC_deg,
      loop_status
    )
  ],
  ns_summary,
  fill = TRUE
)

deg_summary_all <- deg_summary_all[
  loop_status %in% c(
    "Down",
    "Up",
    "NS"
  )
]

deg_summary_all[
  ,
  loop_status := factor(
    loop_status,
    levels = c(
      "Down",
      "Up",
      "NS"
    )
  )
]

gene_counts <- deg_summary_all[
  ,
  .(
    Up = sum(
      log2FC_deg > 1
    ),
    Down = sum(
      log2FC_deg < -1
    )
  ),
  by = loop_status
]

gene_counts[
  ,
  label := paste0(
    "DEGs\n",
    Up,
    " up\n",
    Down,
    " down"
  )
]

stopifnot(
  gene_counts[
    loop_status == "Down",
    Up
  ] == 19,
  gene_counts[
    loop_status == "Down",
    Down
  ] == 106,
  gene_counts[
    loop_status == "Up",
    Up
  ] == 28,
  gene_counts[
    loop_status == "Up",
    Down
  ] == 7,
  gene_counts[
    loop_status == "NS",
    Up
  ] == 758,
  gene_counts[
    loop_status == "NS",
    Down
  ] == 1002
)

p_violin <- ggplot(
  deg_summary_all,
  aes(
    x = loop_status,
    y = log2FC_deg,
    fill = loop_status
  )
) +
  geom_violin(
    scale = "width",
    trim = FALSE
  ) +
  geom_boxplot(
    width = 0.1,
    outlier.shape = NA,
    fill = "white",
    color = "black"
  ) +
  geom_text(
    data = gene_counts,
    aes(
      x = loop_status,
      y = 13,
      label = label
    ),
    inherit.aes = FALSE,
    size = 3.5
  ) +
  stat_compare_means(
    comparisons = list(
      c(
        "Down",
        "Up"
      ),
      c(
        "Down",
        "NS"
      ),
      c(
        "Up",
        "NS"
      )
    ),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = FALSE,
    y.position = c(
      13,
      14,
      15
    ),
    size = 4
  ) +
  scale_fill_manual(
    values = c(
      "Down" = "#377EB8",
      "Up" = "#E41A1C",
      "NS" = "gray70"
    )
  ) +
  coord_cartesian(
    ylim = c(
      -10,
      15
    )
  ) +
  theme_classic(
    base_size = 12
  ) +
  labs(
    x = "Loop Direction",
    y = expression(
      log[2] ~ "RNA Fold Change"
    )
  ) +
  theme(
    legend.position = "none"
  )

ggsave(
  file.path(
    outdir,
    "Figure7D_RNA_by_loop_direction.pdf"
  ),
  p_violin,
  width = 5.5,
  height = 4.5,
  device = cairo_pdf
)

fwrite(
  deg_summary_all,
  file.path(
    source_dir,
    "Figure7D_RNA_by_loop_direction.tsv"
  ),
  sep = "\t"
)

fwrite(
  gene_counts[
    ,
    .(
      loop_status,
      Up,
      Down
    )
  ],
  file.path(
    source_dir,
    "Figure7D_RNA_by_loop_direction_counts.tsv"
  ),
  sep = "\t"
)
