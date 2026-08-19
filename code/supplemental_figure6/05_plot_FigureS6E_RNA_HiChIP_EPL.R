#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IKdata)
  library(ggplot2)
  library(ggExtra)
  library(cowplot)
})

hic_file <- "data/derived/figure6/hic_mats_pool.50kb.z.Rds"
rna_file <- "data/rna/induction_normalized_counts.tsv.gz"

outdir <- "output/supplemental_figure6/final"
source_dir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(hic_file),
  file.exists(rna_file)
)

rna <- fread(rna_file)

required_rna <- c(
  "Gene",
  "M24C_1",
  "M24C_2",
  "M24IK1_1",
  "M24IK1_2"
)

if (!all(required_rna %in% names(rna))) {
  stop(
    "Missing RNA columns: ",
    paste(
      setdiff(required_rna, names(rna)),
      collapse = ", "
    )
  )
}

rna_means <- rna[
  ,
  .(
    gene = Gene,
    mean_CON = rowMeans(
      .SD[, .(M24C_1, M24C_2)],
      na.rm = TRUE
    ),
    mean_IK1 = rowMeans(
      .SD[, .(M24IK1_1, M24IK1_2)],
      na.rm = TRUE
    )
  )
]

rna_means[
  ,
  `:=`(
    log10_CON = log10(mean_CON + 1),
    log10_IK1 = log10(mean_IK1 + 1)
  )
]

hic_obj <- readRDS(hic_file)

mat_1d <- as.data.table(
  hic_obj$IK1_pooled@hic_1d
)

mat_2d_ik1 <- as.data.table(
  hic_obj$IK1_pooled@hic_2d
)

mat_2d_ctrl <- as.data.table(
  hic_obj$CTRL_pooled@hic_2d
)

mat_2d_ik1[
  ,
  id := paste(i, j, sep = "_")
]

mat_2d_ctrl[
  ,
  id := paste(i, j, sep = "_")
]

merged_loops <- merge(
  mat_2d_ik1[
    ,
    .(
      id,
      i,
      j,
      val_ik1 = val
    )
  ],
  mat_2d_ctrl[
    ,
    .(
      id,
      val_ctrl = val
    )
  ],
  by = "id",
  all = TRUE
)

merged_loops[
  is.na(val_ik1),
  val_ik1 := 0
]

merged_loops[
  is.na(val_ctrl),
  val_ctrl := 0
]

merged_loops[
  ,
  `:=`(
    i_start = mat_1d$start[i],
    j_start = mat_1d$start[j],
    chr = as.character(mat_1d$seqnames[i])
  )
]

merged_loops <- merged_loops[
  !is.na(i_start) &
    !is.na(j_start) &
    !is.na(chr)
]

gr_i <- GRanges(
  seqnames = merged_loops$chr,
  ranges = IRanges(
    start = merged_loops$i_start,
    width = 1
  ),
  loop_id = merged_loops$id
)

gr_j <- GRanges(
  seqnames = merged_loops$chr,
  ranges = IRanges(
    start = merged_loops$j_start,
    width = 1
  ),
  loop_id = merged_loops$id
)

anchors_gr <- c(
  gr_i,
  gr_j
)

tx_gr <- IKdata::rna.reference()

tss_gr <- promoters(
  tx_gr,
  upstream = 2000,
  downstream = 2000
)

hits <- findOverlaps(
  anchors_gr,
  tss_gr,
  ignore.strand = TRUE
)

loop_gene_dt <- unique(
  data.table(
    loop_id = anchors_gr$loop_id[
      queryHits(hits)
    ],
    gene = tss_gr$gene_name[
      subjectHits(hits)
    ]
  )
)

loop_gene_dt <- loop_gene_dt[
  !is.na(gene) &
    gene != ""
]

merged_loops[
  ,
  loop_id := id
]

merged <- merge(
  merged_loops,
  loop_gene_dt,
  by = "loop_id",
  all.x = TRUE
)

gene_dt <- merged[
  !is.na(gene),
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

gene_dt[
  ,
  `:=`(
    EPL_CON = fifelse(
      ctrl_sum + ik1_sum + 1 > 0,
      log10(ctrl_sum + ik1_sum + 1),
      NA_real_
    ),
    EPL_IK1 = fifelse(
      ik1_sum + 1 > 0,
      log10(ik1_sum + 1),
      NA_real_
    )
  )
]

merged_gene_signal <- merge(
  rna_means,
  gene_dt[
    ,
    .(
      gene,
      EPL_CON,
      EPL_IK1
    )
  ],
  by = "gene",
  all = FALSE
)

merged_gene_signal <- merged_gene_signal[
  is.finite(log10_CON) &
    is.finite(log10_IK1) &
    is.finite(EPL_CON) &
    is.finite(EPL_IK1)
]

plot_con <- merged_gene_signal[
  mean_CON > 0 &
    is.finite(log10_CON) &
    is.finite(EPL_CON)
]

plot_ik1 <- merged_gene_signal[
  mean_IK1 > 0 &
    is.finite(log10_IK1) &
    is.finite(EPL_IK1)
]

stats_dt <- data.table(
  condition = c(
    "Control",
    "IK1"
  ),
  n = c(
    nrow(plot_con),
    nrow(plot_ik1)
  ),
  spearman_rho = c(
    cor(
      plot_con$log10_CON,
      plot_con$EPL_CON,
      method = "spearman",
      use = "complete.obs"
    ),
    cor(
      plot_ik1$log10_IK1,
      plot_ik1$EPL_IK1,
      method = "spearman",
      use = "complete.obs"
    )
  )
)

stats_dt[
  ,
  spearman_r2 := spearman_rho^2
]

message(
  "Genes plotted: Control = ",
  nrow(plot_con),
  "; IK1 = ",
  nrow(plot_ik1)
)

make_joint_plot <- function(df, xvar, yvar, title, r2) {

  base <- ggplot(
    df,
    aes(
      x = .data[[xvar]],
      y = .data[[yvar]]
    )
  ) +
    geom_point(
      color = "grey45",
      alpha = 0.10,
      size = 0.45
    ) +
    stat_density_2d(
      color = "firebrick",
      linewidth = 0.6,
      bins = 8
    ) +
    annotate(
      "text",
      x = 1.65,
      y = 3.35,
      label = sprintf(
        "r² = %.3f",
        r2
      ),
      size = 4.1
    ) +
    coord_cartesian(
      xlim = c(0, 5.2),
      ylim = c(-1.5, 3.7)
    ) +
    labs(
      title = title,
      x = "RNA expression (log10)",
      y = "H3K27ac EPL intensity (log10)"
    ) +
    theme_classic(
      base_size = 12
    ) +
    theme(
      plot.title = element_text(
        hjust = 0,
        size = 13
      )
    )

  ggExtra::ggMarginal(
    base,
    type = "density",
    margins = "both",
    fill = "#7f5656",
    color = "black",
    alpha = 0.65,
    size = 5
  )
}

p_con <- make_joint_plot(
  plot_con,
  "log10_CON",
  "EPL_CON",
  "Control",
  stats_dt[
    condition == "Control",
    spearman_r2
  ]
)

p_ik1 <- make_joint_plot(
  plot_ik1,
  "log10_IK1",
  "EPL_IK1",
  "IK1",
  stats_dt[
    condition == "IK1",
    spearman_r2
  ]
)

fig <- cowplot::plot_grid(
  p_con,
  p_ik1,
  ncol = 2,
  align = "h",
  axis = "tb"
)

ggsave(
  file.path(
    outdir,
    "SFigure6E_RNA_HiChIP_EPL.pdf"
  ),
  fig,
  width = 9,
  height = 4.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "SFigure6E_RNA_HiChIP_EPL.png"
  ),
  fig,
  width = 9,
  height = 4.5,
  dpi = 300,
  bg = "white"
)

fwrite(
  merged_gene_signal,
  file.path(
    source_dir,
    "SFigure6E_RNA_HiChIP_EPL_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  stats_dt,
  file.path(
    source_dir,
    "SFigure6E_RNA_HiChIP_EPL_statistics.tsv"
  ),
  sep = "\t"
)

cat(
  "Genes plotted: Control =",
  nrow(plot_con),
  "; IK1 =",
  nrow(plot_ik1),
  "\n"
)

print(stats_dt)

cat(
  "\nFigure:\n",
  file.path(
    outdir,
    "SFigure6E_RNA_HiChIP_EPL.pdf"
  ),
  "\n",
  sep = ""
)
