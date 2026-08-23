#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

infile <- paste0(
  "output/figure7/source_data/",
  "Figure7_IK1_ERG_CRISPRi_transcriptome_concordance.tsv.gz"
)

outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

d <- fread(infile)

d <- d[
  is.finite(IK1_log2FC) &
  is.finite(ERG_log2FC)
]

d[
  ,
  IK1_sig_plot :=
    !is.na(IK1_padj) &
    IK1_padj < 0.05 &
    abs(IK1_log2FC) > 1
]

d[
  ,
  ERG_sig_plot :=
    !is.na(ERG_padj) &
    ERG_padj < 0.05 &
    abs(ERG_log2FC) > 1
]

d[
  ,
  plot_class := fifelse(
    IK1_sig_plot &
      ERG_sig_plot &
      IK1_log2FC < 0 &
      ERG_log2FC < 0,
    "Concordant down",
    fifelse(
      IK1_sig_plot &
        ERG_sig_plot &
        IK1_log2FC > 0 &
        ERG_log2FC > 0,
      "Concordant up",
      fifelse(
        IK1_sig_plot &
          ERG_sig_plot &
          sign(IK1_log2FC) != sign(ERG_log2FC),
        "Opposite",
        "Other"
      )
    )
  )
]

n_down <- d[plot_class == "Concordant down", .N]
n_up   <- d[plot_class == "Concordant up", .N]
n_opp  <- d[plot_class == "Opposite", .N]

cor_s <- cor.test(
  d$IK1_log2FC,
  d$ERG_log2FC,
  method = "spearman",
  exact = FALSE
)

label_genes <- c(
  # Concordant down
  "ERG",
  "ITGA6",
  "IL6R",
  "CD34",

  # Concordant up
  "BACH2",
  "ETS1",
  "SPIB",

  # Opposite
  "MPO",
  "RAG1",
  "MS4A1",
  "BAALC"
)

lab <- d[
  gene_name %in% label_genes
]

fwrite(
  d,
  file.path(
    srcdir,
    "Figure7F_IK1_ERG_CRISPRi_concordance.tsv.gz"
  ),
  sep = "\t"
)

stats <- data.table(
  statistic = c(
    "Spearman_rho",
    "Spearman_pvalue",
    "N_genes",
    "N_concordant_down",
    "N_concordant_up",
    "N_opposite"
  ),
  value = c(
    unname(cor_s$estimate),
    cor_s$p.value,
    nrow(d),
    n_down,
    n_up,
    n_opp
  )
)

fwrite(
  stats,
  file.path(
    srcdir,
    "Figure7F_IK1_ERG_CRISPRi_concordance_statistics.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  d,
  aes(
    x = IK1_log2FC,
    y = ERG_log2FC
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.45,
    color = "grey65"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.45,
    color = "grey65"
  ) +

  # Background first
  geom_point(
    data = d[plot_class == "Other"],
    color = "grey80",
    size = 1.8,
    alpha = 1
  ) +

  # Opposite significant genes next
  geom_point(
    data = d[plot_class == "Opposite"],
    aes(color = plot_class),
    size = 2.0,
    alpha = 1
  ) +

  # Concordant genes LAST so they are always visible
  geom_point(
    data = d[plot_class %in% c(
      "Concordant down",
      "Concordant up"
    )],
    aes(color = plot_class),
    size = 2.1,
    alpha = 1
  ) +

  geom_text_repel(
    data = lab,
    aes(label = gene_name),
    size = 3.5,
    min.segment.length = 0,
    box.padding = 0.35,
    point.padding = 0.2,
    max.overlaps = Inf,
    seed = 1
  ) +

  scale_color_manual(
    values = c(
      "Concordant down" = "#3B78C8",
      "Concordant up" = "#E64B3C",
      "Opposite" = "#B36AA5"
    ),
    breaks = c(
      "Concordant down",
      "Concordant up",
      "Opposite"
    ),
    labels = c(
      paste0("Concordant down (n = ", n_down, ")"),
      paste0("Concordant up (n = ", n_up, ")"),
      paste0("Opposite (n = ", n_opp, ")")
    ),
    name = NULL
  ) +

  annotate(
    "text",
    x = Inf,
    y = -Inf,
    label = sprintf(
      "Spearman rho = %.2f",
      unname(cor_s$estimate)
    ),
    hjust = 1.08,
    vjust = -0.7,
    size = 3.5
  ) +

  labs(
    x = "IK1 induction log2 fold change",
    y = "ERG CRISPRi log2 fold change"
  ) +

  theme_classic(base_size = 12) +
  theme(
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    ),
    axis.line = element_blank(),
    axis.text = element_text(
      color = "black"
    ),
    legend.position = "right"
  )

ggsave(
  file.path(
    outdir,
    "Figure7F_IK1_ERG_CRISPRi_concordance.pdf"
  ),
  p,
  width = 6.8,
  height = 5.8,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "Figure7F_IK1_ERG_CRISPRi_concordance.png"
  ),
  p,
  width = 6.8,
  height = 5.8,
  units = "in",
  dpi = 300,
  bg = "white"
)

print(stats)
