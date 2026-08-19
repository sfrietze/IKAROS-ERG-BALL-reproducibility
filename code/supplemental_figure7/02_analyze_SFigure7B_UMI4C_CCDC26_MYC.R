#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(UMI4Cats)
  library(tidyverse)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
})

input_dir <- "data/supplemental_figure7/UMI4C"
out <- "output/supplemental_figure7"

dir.create(
  out,
  recursive = TRUE,
  showWarnings = FALSE
)

colors <- c(
  GFP = "#A6CEE3",
  IK = "#1F78B4"
)

run_umi4c <- function(
  bait,
  count_dir,
  xlim
) {

  files <- list.files(
    count_dir,
    pattern = "_counts.tsv.gz$",
    full.names = TRUE,
    recursive = TRUE
  )

  if (!length(files)) {
    stop(
      "No UMI-4C count files found for ",
      bait,
      " in ",
      count_dir
    )
  }

  colData <- data.frame(
    sampleID = sub(
      "_counts.tsv.gz$",
      "",
      basename(files)
    ),
    file = files,
    stringsAsFactors = FALSE
  ) %>%
    separate(
      sampleID,
      into = c(
        "cell_line",
        "condition",
        "replicate",
        "viewpoint_gene",
        "viewpoint_rep"
      ),
      remove = FALSE,
      fill = "right"
    )

  colData$condition <- sub(
    "^IK1$",
    "IK",
    colData$condition
  )

  colData$viewpoint <- paste0(
    colData$viewpoint_gene,
    "_",
    colData$viewpoint_rep
  )

  umi <- makeUMI4C(
    colData = colData,
    viewpoint_name = bait,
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
      paste0(
        "SFigure7B_",
        bait,
        "_UMI4C_results.tsv"
      )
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
    xlim = xlim,
    ylim = c(0, 25),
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
      paste0(
        "SFigure7B_",
        bait,
        "_UMI4C.pdf"
      )
    ),
    p,
    width = 7,
    height = 5
  )
}

run_umi4c(
  bait = "CCDC26",
  count_dir = file.path(
    input_dir,
    "CCDC26"
  ),
  xlim = c(
    128.8e6,
    130.5e6
  )
)

run_umi4c(
  bait = "MYC_bait1",
  count_dir = file.path(
    input_dir,
    "MYC_bait1"
  ),
  xlim = c(
    126.9e6,
    130.5e6
  )
)
