#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(seqsetvis)
  library(ggplot2)
  library(patchwork)
})

files <- c(
  H3K27ac_CON_rep1 = "data/figure6/h3k27ac_peaks/H3K27ac_CON_rep1.narrowPeak",
  H3K27ac_CON_rep2 = "data/figure6/h3k27ac_peaks/H3K27ac_CON_rep2.narrowPeak",
  H3K27ac_IK1_rep1 = "data/figure6/h3k27ac_peaks/H3K27ac_IK1_rep1.narrowPeak",
  H3K27ac_IK1_rep2 = "data/figure6/h3k27ac_peaks/H3K27ac_IK1_rep2.narrowPeak"
)

stopifnot(all(file.exists(files)))

grs <- seqsetvis::easyLoad_narrowPeak(
  files,
  file_names = names(files)
)

p_heat <- seqsetvis::ssvFeatureBinaryHeatmap(
  grs
)

p_upset <- seqsetvis::ssvFeatureUpset(
  grs
)

outdir <- "output/supplemental_figure6/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

pdf(
  file.path(
    outdir,
    "SFigure6D_H3K27ac_peak_binary_heatmap.pdf"
  ),
  width = 5,
  height = 4.5,
  useDingbats = FALSE
)
print(p_heat)
dev.off()

pdf(
  file.path(
    outdir,
    "SFigure6D_H3K27ac_peak_upset.pdf"
  ),
  width = 6.5,
  height = 5.5,
  useDingbats = FALSE
)
print(p_upset)
dev.off()

cat("Peak set sizes:\n")
print(lengths(grs))
