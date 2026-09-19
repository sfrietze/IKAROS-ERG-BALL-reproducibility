#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

rna_file <- "data/rna/deseq2_results.tsv.gz"
geneset_file <- "data/gsea/sel_gene_sets.rds"
figure_dir <- "output/supplemental_figure1/figures"
source_dir <- "output/supplemental_figure1/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

res <- fread(rna_file)

required <- c("Gene", "stat")
missing <- setdiff(required, names(res))

if (length(missing)) {
  stop("Missing RNA columns: ", paste(missing, collapse = ", "))
}

ranked <- res[
  !is.na(Gene) &
    Gene != "" &
    is.finite(stat),
  .(Gene, stat)
]

ranked <- ranked[
  order(Gene, -abs(stat))
][
  !duplicated(Gene)
]

rank_metric <- ranked$stat
names(rank_metric) <- ranked$Gene
rank_metric <- sort(rank_metric, decreasing = TRUE)

gene_sets <- as.data.table(readRDS(geneset_file))

gene_sets <- gene_sets[
  !is.na(gene_symbol) &
    gene_symbol != "" &
    !is.na(gs_name) &
    gs_name != ""
]

pathways <- split(
  gene_sets$gene_symbol,
  gene_sets$gs_name
)

pathways <- lapply(pathways, unique)

activated <- c(
  "REACTOME_ANTIGEN_ACTIVATES_B_CELL_RECEPTOR_BCR_LEADING_TO_GENERATION_OF_SECOND_MESSENGERS",
  "REACTOME_CD22_MEDIATED_BCR_REGULATION",
  "REACTOME_ELEVATION_OF_CYTOSOLIC_CA2_LEVELS"
)

repressed <- c(
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_MYC_TARGETS_V2"
)

labels <- c(
  REACTOME_ANTIGEN_ACTIVATES_B_CELL_RECEPTOR_BCR_LEADING_TO_GENERATION_OF_SECOND_MESSENGERS =
    "Antigen activates BCR",
  REACTOME_CD22_MEDIATED_BCR_REGULATION =
    "CD22-mediated BCR regulation",
  REACTOME_ELEVATION_OF_CYTOSOLIC_CA2_LEVELS =
    "Elevation of cytosolic Ca2+ levels",
  HALLMARK_E2F_TARGETS =
    "E2F targets",
  HALLMARK_MYC_TARGETS_V1 =
    "MYC targets V1",
  HALLMARK_MYC_TARGETS_V2 =
    "MYC targets V2"
)

colors <- c(
  "Antigen activates BCR" = "#577AB2",
  "CD22-mediated BCR regulation" = "#9A4097",
  "Elevation of cytosolic Ca2+ levels" = "#243B66",
  "E2F targets" = "#577AB2",
  "MYC targets V1" = "#9A4097",
  "MYC targets V2" = "#243B66"
)

missing_sets <- setdiff(
  c(activated, repressed),
  names(pathways)
)

if (length(missing_sets)) {
  stop(
    "Missing gene sets:\n",
    paste(missing_sets, collapse = "\n")
  )
}

running_score <- function(pathway_id, metric) {
  genes <- names(metric)
  hits <- genes %in% pathways[[pathway_id]]

  n <- length(metric)
  nh <- sum(hits)

  if (nh == 0 || nh == n) {
    stop("Invalid pathway overlap: ", pathway_id)
  }

  weights <- abs(metric)
  hit_step <- ifelse(
    hits,
    weights / sum(weights[hits]),
    0
  )

  miss_step <- ifelse(
    hits,
    0,
    1 / (n - nh)
  )

  pathway_label <- unname(labels[pathway_id])

  list(
    curve = data.table(
      rank = seq_len(n),
      score = cumsum(hit_step - miss_step),
      pathway = pathway_label
    ),
    rug = data.table(
      rank = which(hits),
      pathway = pathway_label
    )
  )
}

build_panel <- function(pathway_ids, show_x_title = TRUE) {
  objects <- lapply(
    pathway_ids,
    running_score,
    metric = rank_metric
  )

  curves <- rbindlist(
    lapply(objects, `[[`, "curve")
  )

  rugs <- rbindlist(
    lapply(objects, `[[`, "rug")
  )

  pathway_levels <- unname(labels[pathway_ids])

  curves[, pathway := factor(
    pathway,
    levels = pathway_levels
  )]

  rugs[, pathway := factor(
    pathway,
    levels = pathway_levels
  )]

  rugs[, track := length(pathway_levels) -
    as.numeric(pathway) + 1]

  p_curve <- ggplot(
    curves,
    aes(
      x = rank,
      y = score,
      color = pathway
    )
  ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.55,
      color = "black"
    ) +
    geom_line(linewidth = 1.35) +
    scale_color_manual(
      values = colors[pathway_levels],
      breaks = pathway_levels
    ) +
    scale_x_continuous(
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = "Enrichment Score",
      color = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.7
      ),
      axis.line = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text = element_text(color = "black"),
      axis.title.y = element_text(size = 11),
      legend.position = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.background = element_blank(),
      legend.key.width = grid::unit(0.25, "in"),
      legend.key.height = grid::unit(0.15, "in"),
      legend.text = element_text(size = 9),
      plot.margin = margin(5, 5, 0, 5)
    )

  p_rug <- ggplot(
    rugs,
    aes(
      x = rank,
      xend = rank,
      y = track - 0.32,
      yend = track + 0.32,
      color = pathway
    )
  ) +
    geom_segment(linewidth = 0.7) +
    scale_color_manual(
      values = colors[pathway_levels],
      breaks = pathway_levels
    ) +
    scale_x_continuous(
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      limits = c(
        0.5,
        length(pathway_levels) + 0.5
      ),
      breaks = NULL
    ) +
    labs(
      x = if (show_x_title) {
        "Genes Ranked by DESeq2 Wald statistic"
      } else {
        NULL
      },
      y = "geneset\noverlap"
    ) +
    theme_classic(base_size = 10) +
    theme(
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.7
      ),
      axis.line = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      legend.position = "none",
      plot.margin = margin(0, 5, 5, 5)
    )

  p_curve / p_rug +
    plot_layout(heights = c(3.2, 0.9))
}

p_activated <- build_panel(
  activated,
  show_x_title = FALSE
)

p_repressed <- build_panel(
  repressed,
  show_x_title = TRUE
)

final_plot <- wrap_plots(
  p_activated,
  p_repressed,
  ncol = 1,
  heights = c(1, 1)
)

curve_source <- rbindlist(
  lapply(
    c(activated, repressed),
    function(pathway_id) {
      running_score(
        pathway_id,
        rank_metric
      )$curve
    }
  )
)

fwrite(
  curve_source,
  file.path(
    source_dir,
    "FigureS1E_GSEA_running_scores.tsv.gz"
  ),
  sep = "\t"
)

ggsave(
  file.path(
    figure_dir,
    "FigureS1E_GSEA_curves.pdf"
  ),
  final_plot,
  width = 7.2,
  height = 6.8,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "FigureS1E_GSEA_curves.png"
  ),
  final_plot,
  width = 7.2,
  height = 6.8,
  dpi = 600
)

cat("Ranked genes:", length(rank_metric), "\n")
cat("Ranking metric: DESeq2 Wald statistic\n")
cat("Saved FigureS1E_GSEA_curves.pdf and .png\n")
