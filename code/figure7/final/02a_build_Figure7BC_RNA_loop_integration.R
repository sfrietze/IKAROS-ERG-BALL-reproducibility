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
  "figure7"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure7",
  "final"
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

diff_dt <- as.data.table(
  readRDS(
    file.path(
      data_dir,
      "Figure7B_HiChIP_differential_loops.rds"
    )
  )
)

stopifnot(
  all(
    c(
      "chr1",
      "start1",
      "end1",
      "chr2",
      "start2",
      "end2",
      "logFC",
      "FDR"
    ) %in% names(diff_dt)
  )
)

diff_dt <- diff_dt[
  !is.na(FDR) &
  FDR < 0.05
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

diff_dt[
  ,
  loop_direction := fifelse(
    logFC < 0,
    "Loss",
    "Gain"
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

loop_gene_map <- unique(
  data.table(
    loop_id = anchors_gr$loop_id[
      queryHits(hits)
    ],
    gene = promoters_gr$gene_name[
      subjectHits(hits)
    ]
  )
)

gene_loop_dt <- merge(
  loop_gene_map,
  diff_dt[
    ,
    .(
      loop_id,
      loop_direction,
      loop_logFC = logFC,
      loop_FDR = FDR
    )
  ],
  by = "loop_id"
)

gene_summary <- gene_loop_dt[
  ,
  .(
    n_diff_loops = uniqueN(loop_id),
    n_loss = uniqueN(
      loop_id[
        loop_direction == "Loss"
      ]
    ),
    n_gain = uniqueN(
      loop_id[
        loop_direction == "Gain"
      ]
    ),
    median_loop_logFC = median(
      loop_logFC,
      na.rm = TRUE
    ),
    min_loop_FDR = min(
      loop_FDR,
      na.rm = TRUE
    )
  ),
  by = gene
]

gene_summary[
  ,
  Loop_status := fifelse(
    n_loss > 0 &
    n_gain == 0,
    "Loss",
    fifelse(
      n_gain > 0 &
      n_loss == 0,
      "Gain",
      "Mixed"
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

plot_dt <- merge(
  rna_df[
    ,
    .(
      gene,
      baseMean,
      log2FC_deg = log2FoldChange,
      padj
    )
  ],
  gene_summary,
  by = "gene",
  all.x = TRUE
)

plot_dt[
  is.na(Loop_status),
  Loop_status := "Other"
]

plot_dt <- plot_dt[
  is.finite(log2FC_deg) &
  is.finite(baseMean)
]

ranked_file <- file.path(
  source_dir,
  "Figure7B_ranked_differential_domains.tsv"
)

ranked_dt <- fread(
  ranked_file
)

label_genes <- unique(
  ranked_dt[
    rank <= 20 &
    !is.na(locus_label) &
    locus_label != "",
    as.character(locus_label)
  ]
)

plot_dt[
  ,
  label := fifelse(
    gene %chin% label_genes &
    Loop_status != "Other",
    gene,
    NA_character_
  )
]

plot_dt[
  ,
  Loop_status := factor(
    Loop_status,
    levels = c(
      "Other",
      "Mixed",
      "Loss",
      "Gain"
    )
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
      Loop_status == "Other"
    ],
    color = "grey82",
    alpha = 0.45,
    size = 1
  ) +
  geom_point(
    data = plot_dt[
      Loop_status != "Other"
    ],
    aes(
      color = Loop_status
    ),
    alpha = 1,
    size = 1.5
  ) +
  geom_text_repel(
    data = plot_dt[
      !is.na(label)
    ],
    aes(
      label = label
    ),
    color = "black",
    size = 3.2,
    fontface = "italic",
    box.padding = 0.35,
    point.padding = 0.2,
    max.overlaps = Inf,
    min.segment.length = 0,
    segment.size = 0.2,
    seed = 1
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.35,
    color = "grey40"
  ) +
  scale_color_manual(
    values = c(
      "Mixed" = "grey45",
      "Loss" = "#377EB8",
      "Gain" = "#E41A1C"
    ),
    breaks = c(
      "Loss",
      "Gain",
      "Mixed"
    ),
    name = "Promoter-linked\ndifferential loops"
  ) +
  labs(
    x = expression(
      log[10] * "(mean RNA expression + 1)"
    ),
    y = expression(
      "RNA log"[2] * " fold change (IK1 vs CON)"
    )
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    outdir,
    "QC_Figure7BC_RNA_differential_loop_MA.pdf"
  ),
  p_ma,
  width = 5.2,
  height = 4.5,
  device = cairo_pdf
)

fwrite(
  plot_dt,
  file.path(
    source_dir,
    "Figure7C_RNA_differential_loop_MA.tsv"
  ),
  sep = "\t"
)

fwrite(
  gene_summary,
  file.path(
    source_dir,
    "Figure7C_promoter_linked_differential_loops.tsv"
  ),
  sep = "\t"
)

message(
  "FDR < 0.05 differential loops: ",
  nrow(diff_dt)
)

message(
  "Genes linked to differential-loop anchors: ",
  nrow(gene_summary)
)

message("")
message("Gene loop-status counts:")

print(
  gene_summary[
    ,
    .N,
    by = Loop_status
  ][order(-N)]
)

message(
  "Figure: ",
  file.path(
    outdir,
    "QC_Figure7BC_RNA_differential_loop_MA.pdf"
  )
)


violin_dt <- copy(plot_dt)

violin_dt[
  ,
  RNA_group := fifelse(
    Loop_status == "Other",
    "No differential loop",
    as.character(Loop_status)
  )
]

violin_dt[
  ,
  RNA_group := factor(
    RNA_group,
    levels = c(
      "No differential loop",
      "Loss",
      "Gain",
      "Mixed"
    )
  )
]

violin_stats <- rbindlist(
  lapply(
    c(
      "Loss",
      "Gain",
      "Mixed"
    ),
    function(g) {

      x1 <- violin_dt[
        RNA_group == g,
        log2FC_deg
      ]

      x0 <- violin_dt[
        RNA_group == "No differential loop",
        log2FC_deg
      ]

      wt <- wilcox.test(
        x1,
        x0,
        exact = FALSE
      )

      data.table(
        comparison = paste(
          g,
          "vs No differential loop"
        ),
        group = g,
        n_group = length(x1),
        n_background = length(x0),
        median_group = median(
          x1,
          na.rm = TRUE
        ),
        median_background = median(
          x0,
          na.rm = TRUE
        ),
        median_difference =
          median(x1, na.rm = TRUE) -
          median(x0, na.rm = TRUE),
        pvalue = wt$p.value
      )
    }
  )
)

loss_gain_test <- wilcox.test(
  violin_dt[
    RNA_group == "Loss",
    log2FC_deg
  ],
  violin_dt[
    RNA_group == "Gain",
    log2FC_deg
  ],
  exact = FALSE
)

violin_stats <- rbind(
  violin_stats,
  data.table(
    comparison = "Loss vs Gain",
    group = "Loss_vs_Gain",
    n_group = sum(
      violin_dt$RNA_group == "Loss"
    ),
    n_background = sum(
      violin_dt$RNA_group == "Gain"
    ),
    median_group = median(
      violin_dt[
        RNA_group == "Loss",
        log2FC_deg
      ],
      na.rm = TRUE
    ),
    median_background = median(
      violin_dt[
        RNA_group == "Gain",
        log2FC_deg
      ],
      na.rm = TRUE
    ),
    median_difference =
      median(
        violin_dt[
          RNA_group == "Loss",
          log2FC_deg
        ],
        na.rm = TRUE
      ) -
      median(
        violin_dt[
          RNA_group == "Gain",
          log2FC_deg
        ],
        na.rm = TRUE
      ),
    pvalue = loss_gain_test$p.value
  )
)

violin_stats[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

group_summary <- violin_dt[
  ,
  .(
    n = .N,
    median_RNA_log2FC = median(
      log2FC_deg,
      na.rm = TRUE
    ),
    mean_RNA_log2FC = mean(
      log2FC_deg,
      na.rm = TRUE
    ),
    Q1 = quantile(
      log2FC_deg,
      0.25,
      na.rm = TRUE
    ),
    Q3 = quantile(
      log2FC_deg,
      0.75,
      na.rm = TRUE
    ),
    DEG_up = sum(
      !is.na(padj) &
      padj < 0.05 &
      log2FC_deg > 0
    ),
    DEG_down = sum(
      !is.na(padj) &
      padj < 0.05 &
      log2FC_deg < 0
    )
  ),
  by = RNA_group
]

group_summary[
  ,
  DEG_label := sprintf(
    "DEGs\n%s up\n%s down",
    DEG_up,
    DEG_down
  )
]

label_y <- max(
  violin_dt$log2FC_deg,
  na.rm = TRUE
) + 0.8

group_summary[
  ,
  label_y := label_y
]

p_violin <- ggplot(
  violin_dt,
  aes(
    x = RNA_group,
    y = log2FC_deg,
    fill = RNA_group
  )
) +
  geom_violin(
    scale = "width",
    trim = TRUE,
    linewidth = 0.3
  ) +
  geom_boxplot(
    width = 0.14,
    outlier.shape = NA,
    fill = "white",
    linewidth = 0.35
  ) +
  geom_text(
    data = group_summary,
    aes(
      x = RNA_group,
      y = label_y,
      label = DEG_label
    ),
    inherit.aes = FALSE,
    size = 3.2,
    lineheight = 0.95
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.35,
    color = "grey40"
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 2,
    y = 7.1,
    yend = 7.1,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 1,
    y = 6.9,
    yend = 7.1,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 2,
    xend = 2,
    y = 6.9,
    yend = 7.1,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 1.5,
    y = 7.35,
    label = "FDR = 8.9e-15",
    size = 3.2
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 3,
    y = 8.2,
    yend = 8.2,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 1,
    y = 8.0,
    yend = 8.2,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 3,
    xend = 3,
    y = 8.0,
    yend = 8.2,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 2,
    y = 8.45,
    label = "FDR = 1.0e-7",
    size = 3.2
  ) +
  annotate(
    "segment",
    x = 2,
    xend = 3,
    y = 6.0,
    yend = 6.0,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 2,
    xend = 2,
    y = 5.8,
    yend = 6.0,
    linewidth = 0.35
  ) +
  annotate(
    "segment",
    x = 3,
    xend = 3,
    y = 5.8,
    yend = 6.0,
    linewidth = 0.35
  ) +
  annotate(
    "text",
    x = 2.5,
    y = 6.25,
    label = "FDR = 2.2e-18",
    size = 3.2
  ) +
  scale_fill_manual(
    values = c(
      "No differential loop" = "grey80",
      "Loss" = "#377EB8",
      "Gain" = "#E41A1C",
      "Mixed" = "grey45"
    )
  ) +
  labs(
    x = NULL,
    y = expression(
      "RNA log"[2] * " fold change (IK1 vs CON)"
    )
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7C_RNA_by_loop_status_violin.pdf"
  ),
  p_violin,
  width = 4.6,
  height = 4.5,
  device = cairo_pdf
)

fwrite(
  violin_stats,
  file.path(
    source_dir,
    "Figure7C_RNA_by_loop_status_statistics.tsv"
  ),
  sep = "\t"
)

fwrite(
  group_summary,
  file.path(
    source_dir,
    "Figure7C_RNA_by_loop_status_summary.tsv"
  ),
  sep = "\t"
)

message("")
message("6B-derived MA labels:")
print(
  plot_dt[
    !is.na(label),
    .(
      gene,
      Loop_status,
      log2FC_deg,
      padj,
      n_diff_loops,
      n_loss,
      n_gain
    )
  ][order(log2FC_deg)]
)

message("")
message("RNA by loop-status summary:")
print(group_summary)

message("")
message("Wilcoxon statistics:")
print(violin_stats)
