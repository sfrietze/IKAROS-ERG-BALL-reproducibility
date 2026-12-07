suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(pheatmap)
  library(grid)
})

gene_table_file <- "output/supplemental_tables/FigureS2F_developmental_IK1_concordant_genes.tsv"
matrix_file <- "output/supplemental_figure2/derived/FigureS2F_heatmap_matrices.rds"

figure_dir <- "output/supplemental_figure2/figures"
source_dir <- "output/supplemental_figure2/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

gene_table <- fread(gene_table_file)
mx <- readRDS(matrix_file)

setorder(gene_table, Heatmap_row_order)

healthy_rep_z <- mx$healthy_rep_z[
  gene_table$Gene,
  ,
  drop = FALSE
]

ik_rep_z <- mx$ik_rep_z[
  gene_table$Gene,
  ,
  drop = FALSE
]

heat_mat <- cbind(
  healthy_rep_z,
  ik_rep_z
)

row_annot <- data.frame(
  Cluster = gene_table$Cluster,
  row.names = gene_table$Gene
)

cluster_levels <- c("Early", "mid", "mid-late", "late")

row_annot$Cluster <- factor(
  row_annot$Cluster,
  levels = cluster_levels
)

healthy_samples <- colnames(healthy_rep_z)
ik_samples <- colnames(ik_rep_z)

healthy_stage <- factor(
  rep(
    c("proB", "preBI", "preBII-L", "preBII-S"),
    each = 3
  ),
  levels = c("proB", "preBI", "preBII-L", "preBII-S")
)

ik_group <- factor(
  c(
    "MXP5_CON", "MXP5_CON",
    "PDX2_CON", "PDX2_CON",
    "MXP5_IK1", "MXP5_IK1",
    "PDX2_IK1", "PDX2_IK1"
  ),
  levels = c(
    "MXP5_CON",
    "MXP5_IK1",
    "PDX2_CON",
    "PDX2_IK1"
  )
)

column_annot <- data.frame(
  Group = c(
    as.character(healthy_stage),
    as.character(ik_group)
  )
)

rownames(column_annot) <- colnames(heat_mat)

cluster_counts <- table(row_annot$Cluster)

cluster_labels <- c(
  Early = paste0("early (n=", cluster_counts["Early"], ")"),
  mid = paste0("mid (n=", cluster_counts["mid"], ")"),
  `mid-late` = paste0("mid-late (n=", cluster_counts["mid-late"], ")"),
  late = paste0("late (n=", cluster_counts["late"], ")")
)

row_annot$Cluster_label <- factor(
  cluster_labels[as.character(row_annot$Cluster)],
  levels = cluster_labels[cluster_levels]
)

ph <- pheatmap(
  heat_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = FALSE,
  show_colnames = FALSE,
  annotation_row = row_annot["Cluster_label"],
  annotation_col = column_annot,
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
  breaks = seq(-2.5, 2.5, length.out = 102),
  gaps_col = 12,
  border_color = NA,
  silent = TRUE
)

cluster_membership <- data.table(
  Gene = rownames(heat_mat),
  Cluster = as.character(row_annot$Cluster),
  Cluster_label = as.character(row_annot$Cluster_label)
)

fwrite(
  cluster_membership,
  file.path(
    source_dir,
    "FigureS2F_concordant_heatmap_gene_clusters.tsv"
  ),
  sep = "\t"
)

fwrite(
  as.data.table(
    heat_mat,
    keep.rownames = "Gene"
  ),
  file.path(
    source_dir,
    "FigureS2F_concordant_heatmap_matrix.tsv"
  ),
  sep = "\t"
)

make_cluster_summary <- function(cluster_name) {
  genes <- rownames(heat_mat)[
    row_annot$Cluster == cluster_name
  ]

  h <- healthy_rep_z[
    intersect(genes, rownames(healthy_rep_z)),
    ,
    drop = FALSE
  ]

  k <- ik_rep_z[
    intersect(genes, rownames(ik_rep_z)),
    ,
    drop = FALSE
  ]

  healthy_sample_scores <- colMeans(h, na.rm = TRUE)

  healthy_dt <- data.table(
    sample = names(healthy_sample_scores),
    stage = healthy_stage,
    score = healthy_sample_scores
  )

  healthy_sum <- healthy_dt[
    ,
    .(
      mean = mean(score),
      SEM = sd(score) / sqrt(.N)
    ),
    by = stage
  ]

  ik_sample_scores <- colMeans(k, na.rm = TRUE)

  ik_dt <- data.table(
    sample = names(ik_sample_scores),
    group = ik_group,
    score = ik_sample_scores
  )

  ik_dt[
    ,
    `:=`(
      cell_line = sub("_.*", "", as.character(group)),
      condition = sub(".*_", "", as.character(group))
    )
  ]

  ik_dt[
    ,
    condition := factor(
      condition,
      levels = c("CON", "IK1")
    )
  ]

  ik_sum <- ik_dt[
    ,
    .(
      mean = mean(score),
      SEM = sd(score) / sqrt(.N)
    ),
    by = .(cell_line, condition)
  ]

  list(
    healthy_raw = healthy_dt,
    healthy_summary = healthy_sum,
    ik_raw = ik_dt,
    ik_summary = ik_sum
  )
}

summary_list <- lapply(
  cluster_levels,
  make_cluster_summary
)

names(summary_list) <- cluster_levels

healthy_all <- rbindlist(
  lapply(
    names(summary_list),
    function(x) {
      d <- copy(summary_list[[x]]$healthy_summary)
      d[, Cluster := x]
      d
    }
  )
)

ik_all <- rbindlist(
  lapply(
    names(summary_list),
    function(x) {
      d <- copy(summary_list[[x]]$ik_summary)
      d[, Cluster := x]
      d
    }
  )
)

fwrite(
  healthy_all,
  file.path(
    source_dir,
    "FigureS2F_concordant_heatmap_healthy_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  ik_all,
  file.path(
    source_dir,
    "FigureS2F_concordant_heatmap_induction_summary.tsv"
  ),
  sep = "\t"
)

make_side_plot <- function(cluster_name) {
  h <- healthy_all[Cluster == cluster_name]
  k <- ik_all[Cluster == cluster_name]

  p1 <- ggplot(
    h,
    aes(
      x = stage,
      y = mean,
      group = 1
    )
  ) +
    geom_ribbon(
      aes(
        ymin = mean - SEM,
        ymax = mean + SEM
      ),
      fill = "grey80",
      alpha = 0.7
    ) +
    geom_line(
      color = "black",
      linewidth = 0.9
    ) +
    geom_point(
      size = 2.2
    ) +
    geom_hline(
      yintercept = -1.25,
      linetype = 2,
      color = "grey50"
    ) +
    labs(
      x = NULL,
      y = NULL
    ) +
    theme_classic(base_size = 8) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )

  k[
    ,
    xpos := fifelse(
      cell_line == "MXP5",
      fifelse(condition == "CON", 1, 3),
      fifelse(condition == "CON", 2, 4)
    )
  ]

  p2 <- ggplot(
    k,
    aes(
      x = xpos,
      y = mean,
      group = cell_line
    )
  ) +
    geom_ribbon(
      aes(
        ymin = mean - SEM,
        ymax = mean + SEM,
        fill = cell_line
      ),
      alpha = 0.15,
      color = NA
    ) +
    geom_line(
      color = "black",
      linewidth = 0.9
    ) +
    geom_point(
      aes(shape = cell_line),
      size = 2.2
    ) +
    geom_hline(
      yintercept = -1.25,
      linetype = 2,
      color = "grey50"
    ) +
    scale_x_continuous(
      breaks = c(1, 2, 3, 4),
      labels = c("MXP5\nCON", "PDX2\nCON", "MXP5\nIK1", "PDX2\nIK1")
    ) +
    labs(
      x = NULL,
      y = NULL
    ) +
    theme_classic(base_size = 8) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )

  p1 + p2 + plot_layout(widths = c(1, 1))
}

side_plots <- lapply(
  cluster_levels,
  make_side_plot
)

side_composite <- wrap_plots(
  side_plots,
  ncol = 1
)

pdf(
  file.path(
    figure_dir,
    "FigureS2F_concordant_heatmap.pdf"
  ),
  width = 11,
  height = 6.5
)

grid.newpage()

pushViewport(
  viewport(
    layout = grid.layout(
      nrow = 1,
      ncol = 2,
      widths = unit(
        c(0.58, 0.42),
        "npc"
      )
    )
  )
)

pushViewport(
  viewport(
    layout.pos.row = 1,
    layout.pos.col = 1
  )
)

grid.draw(ph$gtable)
popViewport()

pushViewport(
  viewport(
    layout.pos.row = 1,
    layout.pos.col = 2
  )
)

print(
  side_composite,
  newpage = FALSE
)

popViewport(2)
dev.off()

ggsave(
  file.path(
    figure_dir,
    "FigureS2F_concordant_heatmap_sideplots.pdf"
  ),
  side_composite,
  width = 5,
  height = 7,
  device = cairo_pdf
)

message("Wrote Figure S2F heatmap and side summaries.")
