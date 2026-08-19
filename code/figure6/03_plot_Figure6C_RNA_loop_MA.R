#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(ggrepel)
})

project_dir <- normalizePath(".", mustWork = TRUE)

data_dir <- file.path(
  project_dir,
  "data",
  "figure6"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure6"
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
    "Figure6B_HiChIP_differential_loops.rds"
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
    "Figure6C_promoters_1kb.rds"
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

rna_df <- fread(
  file.path(
    data_dir,
    "Figure6C_MXP5_DESeq2_results.csv"
  )
)

setnames(
  rna_df,
  "Gene",
  "gene"
)

merged_gene_deg <- merge(
  rna_df[
    ,
    .(
      gene,
      log2FC_deg = log2FoldChange,
      baseMean,
      padj
    )
  ],
  gene_dt[
    ,
    .(
      gene,
      log2_fc
    )
  ],
  by = "gene",
  all.x = TRUE
)

merged_gene_deg[
  ,
  plot_label := "Other"
]

merged_gene_deg[
  !is.na(log2_fc) &
    log2_fc > 1 &
    abs(log2FC_deg) > 1,
  plot_label := "Loop gained with IK1"
]

merged_gene_deg[
  !is.na(log2_fc) &
    log2_fc < -1 &
    abs(log2FC_deg) > 1,
  plot_label := "Loop lost with IK1"
]

plot_dt <- merged_gene_deg[
  is.finite(log2FC_deg) &
    is.finite(baseMean)
]

label_genes <- c(
  "MYC",
  "CCDC26",
  "CCND2",
  "PVT1",
  "KLF2",
  "BHLHE40",
  "BCL11A",
  "CEBPA",
  "DUSP7",
  "WT1",
  "CCL2",
  "MRC1",
  "IL1B",
  "FLT3",
  "CD300A",
  "IL6R",
  "ITGA9",
  "LIPC",
  "ARTN",
  "CSF1R",
  "CCR7",
  "IL2RA",
  "PIM1",
  "DTX4",
  "TIFAB"
)

plot_dt[
  ,
  label := fifelse(
    gene %in% label_genes,
    gene,
    NA_character_
  )
]

p_ma <- ggplot(
  plot_dt,
  aes(
    x = log10(
      baseMean + 1
    ),
    y = log2FC_deg
  )
) +
  geom_point(
    data = plot_dt[
      plot_label == "Other"
    ],
    color = "gray80",
    alpha = 0.5,
    size = 1
  ) +
  geom_point(
    data = plot_dt[
      plot_label != "Other"
    ],
    aes(
      color = plot_label
    ),
    alpha = 0.8,
    size = 1.5
  ) +
  geom_text_repel(
    data = plot_dt[
      !is.na(label)
    ],
    aes(
      label = label
    ),
    size = 4.5,
    fontface = "italic",
    box.padding = 0.4,
    max.overlaps = Inf,
    segment.size = 0.2
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.3
  ) +
  scale_color_manual(
    values = c(
      "Loop gained with IK1" = "firebrick",
      "Loop lost with IK1" = "steelblue"
    )
  ) +
  theme_classic(
    base_size = 14
  ) +
  labs(
    title = "MA Plot: DEGs with Differential Loops",
    x = expression(
      "Log"[10] * " Mean Expression"
    ),
    y = expression(
      "RNA Log"[2] * " Fold Change"
    ),
    color = "Loop status"
  )

ggsave(
  file.path(
    outdir,
    "Figure6C_RNA_differential_loop_MA.pdf"
  ),
  p_ma,
  width = 6.5,
  height = 5.5
)

fwrite(
  plot_dt,
  file.path(
    source_dir,
    "Figure6C_RNA_differential_loop_MA.tsv"
  ),
  sep = "\t"
)
