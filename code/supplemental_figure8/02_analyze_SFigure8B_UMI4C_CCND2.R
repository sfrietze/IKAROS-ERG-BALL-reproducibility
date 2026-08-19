#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(UMI4Cats)
  library(tidyverse)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
})

input_dir <- "data/supplemental_figure8/UMI4C"
out <- "output/supplemental_figure8"

dir.create(
  out,
  recursive = TRUE,
  showWarnings = FALSE
)

colors <- c(
  GFP = "#A6CEE3",
  IK = "#1F78B4"
)

files <- list.files(
  file.path(
    input_dir,
    "CCND2"
  ),
  pattern = "_counts.tsv.gz$",
  full.names = TRUE,
  recursive = TRUE
)

if (!length(files)) {
  stop(
    "No UMI-4C count files found for CCND2"
  )
}

colData <- data.frame(
  sampleID = basename(
    dirname(
      dirname(files)
    )
  ),
  file = files,
  stringsAsFactors = FALSE
) %>%
  separate(
    sampleID,
    into = c(
      "cell_line",
      "condition",
      "replicate"
    ),
    remove = FALSE
  )

colData$condition <- sub(
  "^IK1$",
  "IK",
  colData$condition
)

colData$viewpoint_gene <- "CCND2"
colData$viewpoint_rep <- "1"
colData$viewpoint <- "CCND2_1"

umi <- makeUMI4C(
  colData = colData,
  viewpoint_name = "CCND2",
  grouping = "condition",
  ref_umi4c = c(
    condition = "GFP"
  ),
  bait_expansion = 1.5e6
)

windows <- makeWindowFragments(
  umi,
  n_frags = 8
)

interactions <- callInteractions(
  umi4c = umi,
  design = ~condition,
  query_regions = windows,
  padj_threshold = 0.01,
  zscore_threshold = 2
)

significant <- getSignInteractions(
  interactions
)

umi_fisher <- fisherUMI4C(
  umi4c = umi,
  grouping = "condition",
  query_regions = significant,
  filter_low = 20
)

results <- resultsUMI4C(
  umi_fisher,
  ordered = TRUE,
  counts = TRUE,
  format = "data.frame"
)

write.table(
  results,
  file = file.path(
    out,
    "SFigure8B_CCND2_UMI4C_results.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

p <- plotUMI4C(
  umi4c = umi_fisher,
  grouping = "condition",
  TxDb =
    TxDb.Hsapiens.UCSC.hg38.knownGene,
  xlim = c(
    3.5e6,
    5.0e6
  ),
  ylim = c(
    0,
    25
  ),
  rel_heights = c(
    0.34,
    0.35,
    0.10,
    0.21
  ),
  colors = colors
)

ggsave(
  file.path(
    out,
    "SFigure8B_CCND2_UMI4C.pdf"
  ),
  p,
  width = 7,
  height = 5
)
