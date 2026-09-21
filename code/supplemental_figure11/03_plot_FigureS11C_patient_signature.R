#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

src <- "output/figure8/final/source_data"
outdir <- "output/supplemental_figure11"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

scores <- fread(file.path(
  src,
  "Figure8I_patient_23gene_signature_scores.tsv"
))

genes <- fread(file.path(
  src,
  "Figure8I_patient_representative_gene_CPM.tsv"
))

tests <- fread(file.path(
  src,
  "Figure8I_patient_23gene_individual_gene_tests.tsv"
))

sigtest <- fread(file.path(
  src,
  "Figure8I_patient_23gene_signature_test.tsv"
))

genes <- genes[gene %in% c("ADGRF1", "ITGA6")]

tests <- tests[gene_name %in% c("ADGRF1", "ITGA6")]

group_colors <- c(
  "IKZF1-del" = "#61C3C7",
  "WT" = "#294394"
)

scores[, group := factor(group, levels = c("IKZF1-del", "WT"))]
genes[, group := factor(group, levels = c("IKZF1-del", "WT"))]
genes[, gene := factor(gene, levels = c("ADGRF1", "ITGA6"))]

p_sig <- ggplot(
  scores,
  aes(x = group, y = signature_score, colour = group)
) +
  geom_boxplot(
    width = 0.62,
    fill = NA,
    outlier.shape = NA,
    linewidth = 0.8
  ) +
  geom_point(
    position = position_jitter(width = 0.04, seed = 2),
    size = 2,
    alpha = 0.9
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(scores$signature_score) +
      0.12 * diff(range(scores$signature_score)),
    label = paste0(
      "P = ",
      formatC(sigtest$two_sided_wilcox_p[1],
              format = "f", digits = 3)
    ),
    size = 3.2
  ) +
  scale_colour_manual(values = group_colors) +
  labs(
    x = NULL,
    y = "23-gene signature score"
  ) +
  guides(colour = "none") +
  theme_classic(base_size = 10)

genes <- merge(
  genes,
  tests[, .(gene = gene_name, padj_BH)],
  by = "gene",
  all.x = TRUE
)

gene_labels <- genes[
  ,
  .(y = max(CPM) * 1.08),
  by = gene
]

gene_labels <- merge(
  gene_labels,
  tests[, .(
    gene = gene_name,
    padj_BH
  )],
  by = "gene"
)

gene_labels[
  ,
  label := paste0(
    "FDR = ",
    formatC(padj_BH, format = "f", digits = 3)
  )
]

p_genes <- ggplot(
  genes,
  aes(x = group, y = CPM, colour = group)
) +
  geom_boxplot(
    width = 0.60,
    fill = NA,
    outlier.shape = NA,
    linewidth = 0.7
  ) +
  geom_point(
    position = position_jitter(width = 0.035, seed = 2),
    size = 1.6,
    alpha = 0.85
  ) +
  facet_wrap(
    ~ gene,
    scales = "free_y",
    nrow = 1
  ) +
  geom_text(
    data = gene_labels,
    aes(x = 1.5, y = y, label = label),
    inherit.aes = FALSE,
    size = 3
  ) +
  scale_colour_manual(values = group_colors) +
  labs(
    x = NULL,
    y = "CPM"
  ) +
  guides(colour = "none") +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "italic")
  )

p <- p_sig + p_genes +
  plot_layout(widths = c(0.8, 1.6))

ggsave(
  file.path(outdir, "FigureS11C_patient_signature.pdf"),
  p,
  width = 6.2,
  height = 3.2,
  device = cairo_pdf
)

ggsave(
  file.path(outdir, "FigureS11C_patient_signature.png"),
  p,
  width = 6.2,
  height = 3.2,
  dpi = 400,
  bg = "white"
)

fwrite(
  scores,
  file.path(srcdir, "FigureS11C_23gene_signature_scores.tsv"),
  sep = "\t"
)

fwrite(
  genes,
  file.path(srcdir, "FigureS11C_ADGRF1_ITGA6_expression.tsv"),
  sep = "\t"
)

cat("Wrote Figure S11C\n")
