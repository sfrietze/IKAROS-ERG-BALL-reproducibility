#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

infile <- paste0(
  "output/figure7/source_data/",
  "Figure7_IK1_ERG_CRISPRi_ERG_rescue_integration.tsv.gz"
)

outdir <- "output/figure7/final/source_data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

d <- fread(infile)

required <- c(
  "gene_name",
  "IK1_log2FC",
  "IK1_padj",
  "ERG_log2FC",
  "ERG_padj",
  "rescue_low_log2FC",
  "rescue_low_padj",
  "rescue_high_log2FC",
  "rescue_high_padj"
)

stopifnot(all(required %in% names(d)))

## Same thresholds used in the Figure 7 concordance analysis
d[
  ,
  IK1_sig_class :=
    !is.na(IK1_padj) &
    IK1_padj < 0.05 &
    abs(IK1_log2FC) > 1
]

d[
  ,
  ERG_sig_class :=
    !is.na(ERG_padj) &
    ERG_padj < 0.05 &
    abs(ERG_log2FC) > 1
]

d[
  ,
  IK1_direction := fcase(
    IK1_sig_class & IK1_log2FC < 0, "Down",
    IK1_sig_class & IK1_log2FC > 0, "Up",
    default = "NS"
  )
]

d[
  ,
  ERG_direction := fcase(
    ERG_sig_class & ERG_log2FC < 0, "Down",
    ERG_sig_class & ERG_log2FC > 0, "Up",
    default = "NS"
  )
]

## ------------------------------------------------------------
## Primary IK1 x ERG classification
## ------------------------------------------------------------

d[
  ,
  IK1_ERG_class := fcase(

    IK1_direction == "Down" &
      ERG_direction == "Down",
    "Concordant down",

    IK1_direction == "Up" &
      ERG_direction == "Up",
    "Concordant up",

    IK1_direction == "Down" &
      ERG_direction == "Up",
    "Opposite: IK1 down / ERG up",

    IK1_direction == "Up" &
      ERG_direction == "Down",
    "Opposite: IK1 up / ERG down",

    IK1_direction != "NS" &
      ERG_direction == "NS",
    "IK1-specific",

    IK1_direction == "NS" &
      ERG_direction != "NS",
    "ERG-specific",

    default = "Neither"
  )
]

## ------------------------------------------------------------
## Rescue classification
##
## Rescue direction is defined relative to ERG CRISPRi:
## ERG loss down -> expected rescue up
## ERG loss up   -> expected rescue down
## ------------------------------------------------------------

d[
  ,
  rescue_low_sig :=
    !is.na(rescue_low_padj) &
    rescue_low_padj < 0.05
]

d[
  ,
  rescue_high_sig :=
    !is.na(rescue_high_padj) &
    rescue_high_padj < 0.05
]

d[
  ,
  rescue_low_expected := fcase(
    ERG_direction == "Down" &
      rescue_low_sig &
      rescue_low_log2FC > 0,
    TRUE,

    ERG_direction == "Up" &
      rescue_low_sig &
      rescue_low_log2FC < 0,
    TRUE,

    default = FALSE
  )
]

d[
  ,
  rescue_high_expected := fcase(
    ERG_direction == "Down" &
      rescue_high_sig &
      rescue_high_log2FC > 0,
    TRUE,

    ERG_direction == "Up" &
      rescue_high_sig &
      rescue_high_log2FC < 0,
    TRUE,

    default = FALSE
  )
]

d[
  ,
  rescue_class := fcase(

    rescue_low_expected &
      rescue_high_expected,
    "Rescued at both doses",

    !rescue_low_expected &
      rescue_high_expected,
    "Rescued at high dose only",

    rescue_low_expected &
      !rescue_high_expected,
    "Rescued at low dose only",

    default = "No significant expected rescue"
  )
]

## ------------------------------------------------------------
## High-confidence three-way mechanistic classes
## ------------------------------------------------------------

d[
  ,
  mechanistic_class := fcase(

    IK1_ERG_class == "Concordant down" &
      rescue_high_expected,
    "IK1 down / ERG loss down / ERG rescue up",

    IK1_ERG_class == "Concordant up" &
      rescue_high_expected,
    "IK1 up / ERG loss up / ERG rescue down",

    IK1_ERG_class == "ERG-specific" &
      ERG_direction == "Down" &
      rescue_high_expected,
    "ERG-specific down / rescued up",

    IK1_ERG_class == "ERG-specific" &
      ERG_direction == "Up" &
      rescue_high_expected,
    "ERG-specific up / rescued down",

    IK1_ERG_class == "Opposite: IK1 down / ERG up" &
      rescue_high_expected,
    "Opposite IK1 down / ERG up / rescued down",

    IK1_ERG_class == "Opposite: IK1 up / ERG down" &
      rescue_high_expected,
    "Opposite IK1 up / ERG down / rescued up",

    default = "Other"
  )
]

## ------------------------------------------------------------
## Export full classification
## ------------------------------------------------------------

fwrite(
  d,
  file.path(
    outdir,
    "Figure7_IK1_ERG_gene_classification.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Summary tables
## ------------------------------------------------------------

class_summary <- d[
  ,
  .N,
  by = .(
    IK1_ERG_class
  )
][order(-N)]

rescue_summary <- d[
  IK1_ERG_class != "Neither",
  .N,
  by = .(
    IK1_ERG_class,
    rescue_class
  )
][order(IK1_ERG_class, rescue_class)]

mechanistic_summary <- d[
  mechanistic_class != "Other",
  .N,
  by = mechanistic_class
][order(-N)]

threeway_summary <- d[
  ,
  .N,
  by = .(
    IK1_direction,
    ERG_direction,
    rescue_high_expected
  )
][order(IK1_direction, ERG_direction, -rescue_high_expected)]

fwrite(
  class_summary,
  file.path(
    outdir,
    "Figure7_IK1_ERG_gene_class_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  rescue_summary,
  file.path(
    outdir,
    "Figure7_IK1_ERG_rescue_class_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  mechanistic_summary,
  file.path(
    outdir,
    "Figure7_IK1_ERG_mechanistic_class_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  threeway_summary,
  file.path(
    outdir,
    "Figure7_IK1_ERG_threeway_summary.tsv"
  ),
  sep = "\t"
)

## Individual gene lists
for (cl in unique(d$IK1_ERG_class)) {

  tag <- gsub("[^A-Za-z0-9]+", "_", cl)
  tag <- gsub("_+$", "", tag)

  fwrite(
    d[
      IK1_ERG_class == cl
    ],
    file.path(
      outdir,
      paste0(
        "Figure7_class_",
        tag,
        ".tsv.gz"
      )
    ),
    sep = "\t"
  )
}

cat("\n===== IK1 x ERG CLASSES =====\n")
print(class_summary)

cat("\n===== RESCUE WITHIN IK1 x ERG CLASSES =====\n")
print(rescue_summary)

cat("\n===== HIGH-CONFIDENCE THREE-WAY CLASSES =====\n")
print(mechanistic_summary)

cat("\n===== THREE-WAY DIRECTION SUMMARY =====\n")
print(threeway_summary)
