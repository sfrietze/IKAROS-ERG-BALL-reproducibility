#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

infile <- "output/figure8/source_data/Figure7_ERG_CRISPRi_PCA_primary_PDX2_rep1_rep2.tsv"
outdir <- "output/supplemental_figure10"
srcdir <- file.path(outdir, "source_data")

dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

d <- read.delim(infile, stringsAsFactors = FALSE, check.names = FALSE)

d <- subset(
  d,
  primary_analysis == "yes" &
    guide %in% c("NT1", "NT2", "ERG_g1", "ERG_g2")
)

guide_map <- c(
  ERG_g1 = "ERG-g1",
  ERG_g2 = "ERG-g2",
  NT1 = "NT-1",
  NT2 = "NT-2"
)

guide_cols <- c(
  "ERG-g1" = "#FDBF7B",
  "ERG-g2" = "#F6802A",
  "NT-1" = "#111111",
  "NT-2" = "#6B6B6B"
)

d$sgRNA <- factor(
  unname(guide_map[d$guide]),
  levels = names(guide_cols)
)

d$plot_label <- paste0(d$sgRNA, "_", d$replicate)

stopifnot(
  "PC1_variance_percent" %in% names(d),
  "PC2_variance_percent" %in% names(d)
)

pc1_pct <- unique(d$PC1_variance_percent)
pc2_pct <- unique(d$PC2_variance_percent)

stopifnot(
  length(pc1_pct) == 1,
  length(pc2_pct) == 1,
  is.finite(pc1_pct),
  is.finite(pc2_pct)
)

xlab_txt <- sprintf("PC1 (%.1f%%)", pc1_pct)
ylab_txt <- sprintf("PC2 (%.1f%%)", pc2_pct)

write.table(
  d,
  file.path(srcdir, "FigureS10G_ERG_CRISPRi_PCA.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

p <- ggplot(d, aes(PC1, PC2, color = sgRNA)) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey70"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey70"
  ) +
  geom_point(
    size = 4,
    shape = 16
  ) +
  geom_text_repel(
    aes(label = plot_label),
    color = "black",
    size = 4.2,
    box.padding = 0.4,
    point.padding = 0.3,
    min.segment.length = 0,
    segment.color = "grey45",
    seed = 1,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = guide_cols,
    breaks = names(guide_cols),
    drop = TRUE
  ) +
  labs(
    x = xlab_txt,
    y = ylab_txt,
    color = "sgRNA"
  ) +
  theme_classic(base_size = 16) +
  theme(
    axis.title = element_text(size = 18, color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.line = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    ),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 15),
    legend.key = element_blank()
  )

ggsave(
  file.path(outdir, "FigureS10G_ERG_CRISPRi_PCA.pdf"),
  p,
  width = 7.4,
  height = 6.2,
  device = cairo_pdf
)

ggsave(
  file.path(outdir, "FigureS10G_ERG_CRISPRi_PCA.png"),
  p,
  width = 7.4,
  height = 6.2,
  dpi = 600,
  bg = "white"
)

message("Wrote Figure S10G")
