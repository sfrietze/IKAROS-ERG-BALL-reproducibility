#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(AnnotationDbi)
})

de_file <- "output/figure7/source_data/Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
chip_file <- "output/supplemental_tables/TableS7_ChIP_consensus_peaks.tsv.gz"
txdb_file <- "output/figure3/derived/gencode.v36.txdb.sqlite"

source_dir <- "output/figure7/source_data"
figure_dir <- "output/figure7/figures"

dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(de_file),
  file.exists(chip_file),
  file.exists(txdb_file)
)

de <- fread(de_file)
chip <- fread(chip_file)

chip <- chip[
  toupper(factor) == "ERG"
]

stopifnot(
  nrow(chip) > 0L,
  all(c(
    "condition",
    "chrom",
    "start",
    "end",
    "overlap_class"
  ) %in% names(chip))
)

chip[
  ,
  peak_state := fifelse(
    tolower(overlap_class) == "shared",
    "shared",
    fifelse(
      toupper(condition) == "CON",
      "CON_specific",
      fifelse(
        toupper(condition) == "IK1",
        "IK1_specific",
        NA_character_
      )
    )
  )
]

stopifnot(!anyNA(chip$peak_state))

peaks <- GRanges(
  seqnames = chip$chrom,
  ranges = IRanges(
    start = chip$start,
    end = chip$end
  )
)

mcols(peaks)$peak_id <- chip$peak_id
mcols(peaks)$condition <- chip$condition
mcols(peaks)$peak_state <- chip$peak_state
mcols(peaks)$score <- chip$score

txdb <- AnnotationDbi::loadDb(txdb_file)

gene_gr <- genes(txdb)

gene_ids <- names(gene_gr)

gene_tss <- promoters(
  gene_gr,
  upstream = 0,
  downstream = 1
)

hits <- distanceToNearest(
  peaks,
  gene_tss,
  ignore.strand = TRUE
)

peak_gene <- data.table(
  peak_index = queryHits(hits),
  gene_index = subjectHits(hits),
  distance_to_TSS = mcols(hits)$distance
)

peak_gene[
  ,
  `:=`(
    peak_id = mcols(peaks)$peak_id[peak_index],
    condition = mcols(peaks)$condition[peak_index],
    peak_state = mcols(peaks)$peak_state[peak_index],
    score = mcols(peaks)$score[peak_index],
    chrom = as.character(seqnames(peaks))[peak_index],
    start = start(peaks)[peak_index],
    end = end(peaks)[peak_index],
    gene_id = gene_ids[gene_index]
  )
]

peak_gene[
  ,
  gene_id := sub(
    "\\..*$",
    "",
    gene_id
  )
]

setcolorder(
  peak_gene,
  c(
    "peak_id",
    "chrom",
    "start",
    "end",
    "condition",
    "peak_state",
    "score",
    "gene_id",
    "distance_to_TSS"
  )
)

fwrite(
  peak_gene,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ERG_ChIP_peak_to_gene.tsv.gz"
  ),
  sep = "\t"
)

gene_chip <- peak_gene[
  ,
  .(
    ERG_bound = TRUE,
    n_ERG_peaks = uniqueN(peak_id),
    n_shared = uniqueN(
      peak_id[peak_state == "shared"]
    ),
    n_CON_specific = uniqueN(
      peak_id[peak_state == "CON_specific"]
    ),
    n_IK1_specific = uniqueN(
      peak_id[peak_state == "IK1_specific"]
    ),
    min_distance_to_TSS = min(
      distance_to_TSS,
      na.rm = TRUE
    )
  ),
  by = gene_id
]

gene_chip[
  ,
  chip_class := fifelse(
    n_CON_specific > 0 &
      n_shared == 0 &
      n_IK1_specific == 0,
    "CON-specific",
    fifelse(
      n_IK1_specific > 0 &
        n_shared == 0 &
        n_CON_specific == 0,
      "IK1-specific",
      fifelse(
        n_shared > 0 &
          n_CON_specific == 0 &
          n_IK1_specific == 0,
        "Shared",
        "Mixed"
      )
    )
  )
]

de[
  ,
  gene_id := sub(
    "\\..*$",
    "",
    gene_id
  )
]

integrated <- merge(
  de,
  gene_chip,
  by = "gene_id",
  all.x = TRUE
)

integrated[
  is.na(ERG_bound),
  `:=`(
    ERG_bound = FALSE,
    n_ERG_peaks = 0L,
    n_shared = 0L,
    n_CON_specific = 0L,
    n_IK1_specific = 0L,
    chip_class = "Unbound"
  )
]

integrated[
  ,
  ERG_shared := n_shared > 0
]

integrated[
  ,
  ERG_CON_specific := n_CON_specific > 0
]

integrated[
  ,
  ERG_IK1_specific := n_IK1_specific > 0
]

integrated[
  ,
  DEG_class := fifelse(
    significant &
      log2FoldChange > 1,
    "Downstream up",
    fifelse(
      significant &
        log2FoldChange < -1,
      "Downstream down",
      "Not significant"
    )
  )
]

fwrite(
  integrated,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ChIP_gene_integration.tsv.gz"
  ),
  sep = "\t"
)

features <- c(
  ERG_bound = "Any ERG peak",
  ERG_shared = "Shared ERG peak",
  ERG_CON_specific = "CON-specific ERG peak",
  ERG_IK1_specific = "IK1-specific ERG peak"
)

directions <- c(
  Up = "Up",
  Down = "Down"
)

enrichment <- rbindlist(
  lapply(
    names(directions),
    function(direction_name) {

      is_deg <- if (direction_name == "Up") {
        integrated$significant &
          integrated$log2FoldChange > 1
      } else {
        integrated$significant &
          integrated$log2FoldChange < -1
      }

      rbindlist(
        lapply(
          names(features),
          function(feature_col) {

            is_bound <- integrated[[feature_col]]

            tab <- table(
              DEG = is_deg,
              Bound = is_bound
            )

            if (!all(dim(tab) == c(2, 2))) {
              return(NULL)
            }

            ft <- fisher.test(tab)

            data.table(
              DEG_direction = direction_name,
              feature = features[[feature_col]],
              DEG_bound = sum(
                is_deg & is_bound,
                na.rm = TRUE
              ),
              DEG_total = sum(
                is_deg,
                na.rm = TRUE
              ),
              background_bound = sum(
                !is_deg & is_bound,
                na.rm = TRUE
              ),
              background_total = sum(
                !is_deg,
                na.rm = TRUE
              ),
              odds_ratio = unname(ft$estimate),
              conf_low = ft$conf.int[1],
              conf_high = ft$conf.int[2],
              pvalue = ft$p.value
            )
          }
        ),
        fill = TRUE
      )
    }
  ),
  fill = TRUE
)

enrichment[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

fwrite(
  enrichment,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ChIP_enrichment_statistics.tsv"
  ),
  sep = "\t"
)

enrichment_plot <- copy(
  enrichment[
    feature %in% c(
      "Any ERG peak",
      "Shared ERG peak",
      "CON-specific ERG peak"
    )
  ]
)

enrichment_plot[
  ,
  feature := factor(
    feature,
    levels = rev(c(
      "Any ERG peak",
      "Shared ERG peak",
      "CON-specific ERG peak"
    ))
  )
]

fwrite(
  enrichment_plot,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ChIP_enrichment_plot_data.tsv"
  ),
  sep = "\t"
)

p_or <- ggplot(
  enrichment_plot,
  aes(
    x = odds_ratio,
    y = feature,
    color = DEG_direction
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_errorbar(
    aes(
      xmin = conf_low,
      xmax = conf_high
    ),
    width = 0.14,
    orientation = "y",
    position = position_dodge(width = 0.42)
  ) +
  geom_point(
    size = 3.2,
    position = position_dodge(width = 0.42)
  ) +
  scale_x_log10(
    breaks = c(0.5, 1, 2, 4, 8)
  ) +
  scale_color_manual(
    values = c(
      "Down" = "#577AB2",
      "Up" = "#991B1B"
    ),
    labels = c(
      "Down" = "Downregulated",
      "Up" = "Upregulated"
    )
  ) +
  labs(
    x = "Odds ratio",
    y = NULL,
    color = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top"
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_ChIP_enrichment.pdf"
  ),
  p_or,
  width = 5.6,
  height = 3.8,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_ChIP_enrichment.png"
  ),
  p_or,
  width = 5.6,
  height = 3.8,
  dpi = 300
)

plot_dt <- integrated[
  is.finite(log2FoldChange) &
    chip_class %in% c(
      "Unbound",
      "Shared",
      "CON-specific"
    )
]

plot_dt[
  ,
  chip_class := factor(
    chip_class,
    levels = c(
      "Unbound",
      "Shared",
      "CON-specific"
    )
  )
]

lfc_summary <- plot_dt[
  ,
  .(
    n = .N,
    median_log2FC = median(
      log2FoldChange,
      na.rm = TRUE
    ),
    mean_log2FC = mean(
      log2FoldChange,
      na.rm = TRUE
    )
  ),
  by = chip_class
]

lfc_stats <- rbindlist(
  list(
    {
      a <- plot_dt[
        chip_class == "CON-specific",
        log2FoldChange
      ]
      b <- plot_dt[
        chip_class == "Unbound",
        log2FoldChange
      ]
      wt <- wilcox.test(
        a,
        b,
        exact = FALSE
      )
      data.table(
        comparison = "CON-specific_vs_Unbound",
        n_group1 = length(a),
        n_group2 = length(b),
        median_group1 = median(a, na.rm = TRUE),
        median_group2 = median(b, na.rm = TRUE),
        pvalue = wt$p.value
      )
    },
    {
      a <- plot_dt[
        chip_class == "Shared",
        log2FoldChange
      ]
      b <- plot_dt[
        chip_class == "Unbound",
        log2FoldChange
      ]
      wt <- wilcox.test(
        a,
        b,
        exact = FALSE
      )
      data.table(
        comparison = "Shared_vs_Unbound",
        n_group1 = length(a),
        n_group2 = length(b),
        median_group1 = median(a, na.rm = TRUE),
        median_group2 = median(b, na.rm = TRUE),
        pvalue = wt$p.value
      )
    },
    {
      a <- plot_dt[
        chip_class == "CON-specific",
        log2FoldChange
      ]
      b <- plot_dt[
        chip_class == "Shared",
        log2FoldChange
      ]
      wt <- wilcox.test(
        a,
        b,
        exact = FALSE
      )
      data.table(
        comparison = "CON-specific_vs_Shared",
        n_group1 = length(a),
        n_group2 = length(b),
        median_group1 = median(a, na.rm = TRUE),
        median_group2 = median(b, na.rm = TRUE),
        pvalue = wt$p.value
      )
    }
  )
)

lfc_stats[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

fwrite(
  lfc_summary,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_log2FC_by_ERG_ChIP_class_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  lfc_stats,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_log2FC_by_ERG_ChIP_class_statistics.tsv"
  ),
  sep = "\t"
)

p_lfc <- ggplot(
  plot_dt,
  aes(
    x = chip_class,
    y = log2FoldChange,
    fill = chip_class
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_boxplot(
    width = 0.62,
    outlier.shape = NA,
    linewidth = 0.45
  ) +
  scale_fill_manual(
    values = c(
      "Unbound" = "grey75",
      "Shared" = "#7A9CC6",
      "CON-specific" = "#991B1B"
    )
  ) +
  labs(
    x = NULL,
    y = expression(
      "ERG CRISPRi " *
        log[2] *
        " fold change"
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none"
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_log2FC_by_ERG_ChIP_class.pdf"
  ),
  p_lfc,
  width = 4.5,
  height = 4.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_log2FC_by_ERG_ChIP_class.png"
  ),
  p_lfc,
  width = 4.5,
  height = 4.2,
  dpi = 300
)

composition <- integrated[
  significant == TRUE,
  .(
    N = .N
  ),
  by = .(
    direction = fifelse(
      log2FoldChange > 0,
      "Up",
      "Down"
    ),
    chip_class
  )
]

composition[
  ,
  percent := 100 * N / sum(N),
  by = direction
]

fwrite(
  composition,
  file.path(
    source_dir,
    "Figure7_ERG_CRISPRi_ChIP_DEG_composition.tsv"
  ),
  sep = "\t"
)

composition[
  ,
  chip_class := factor(
    chip_class,
    levels = c(
      "Unbound",
      "Shared",
      "CON-specific",
      "IK1-specific",
      "Mixed"
    )
  )
]

p_comp <- ggplot(
  composition,
  aes(
    x = direction,
    y = percent,
    fill = chip_class
  )
) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.25
  ) +
  labs(
    x = NULL,
    y = "ERG CRISPRi DEGs (%)",
    fill = "ERG ChIP class"
  ) +
  theme_classic(
    base_size = 11
  )

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_ChIP_DEG_composition.pdf"
  ),
  p_comp,
  width = 5.3,
  height = 4.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    figure_dir,
    "Figure7_ERG_CRISPRi_ChIP_DEG_composition.png"
  ),
  p_comp,
  width = 5.3,
  height = 4.5,
  dpi = 300
)

cat("\n===== ERG PEAK STATES =====\n")
print(
  chip[
    ,
    .N,
    by = .(
      condition,
      peak_state
    )
  ][
    order(condition, peak_state)
  ]
)

cat("\n===== ERG-BOUND GENES =====\n")
print(
  gene_chip[
    ,
    .N,
    by = chip_class
  ][
    order(-N)
  ]
)

cat("\n===== CRISPRI DEG / ERG CHIP ENRICHMENT =====\n")
print(
  enrichment[
    ,
    .(
      DEG_direction,
      feature,
      DEG_bound,
      DEG_total,
      odds_ratio,
      pvalue,
      FDR
    )
  ]
)


cat("\n===== LOG2FC BY ERG CHIP CLASS =====\n")
print(lfc_summary)

cat("\n===== LOG2FC CLASS TESTS =====\n")
print(lfc_stats)

cat("\nIntegration complete.\n")
