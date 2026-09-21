#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

outdir <- "output/supplemental_figure11"
srcdir <- file.path(outdir, "source_data")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

## ------------------------------------------------------------
## Inputs
## ------------------------------------------------------------

crispri_file <- paste0(
  "output/figure8/source_data/",
  "Figure7_ERG_CRISPRi_DESeq2_primary.tsv.gz"
)

low_file <- paste0(
  "output/figure8/source_data/",
  "Figure7_ERG_rescue_DESeq2_DOX_OHT_low_vs_DOX.tsv.gz"
)

high_file <- paste0(
  "output/figure8/source_data/",
  "Figure7_ERG_rescue_DESeq2_DOX_OHT_high_vs_DOX.tsv.gz"
)

## ------------------------------------------------------------
## Read ERG CRISPRi
## ------------------------------------------------------------

cr <- fread(crispri_file)

## accommodate gene_name vs Gene if necessary
if (!"gene_name" %in% names(cr)) {
  if ("Gene" %in% names(cr)) {
    setnames(cr, "Gene", "gene_name")
  } else {
    stop("Cannot find gene symbol column in CRISPRi table")
  }
}

cr <- cr[
  !is.na(gene_name) &
  gene_name != "" &
  is.finite(log2FoldChange),
  .(
    gene_name,
    CRISPRi_log2FC = log2FoldChange,
    CRISPRi_padj = padj
  )
]

## one row per symbol
setorder(cr, gene_name, CRISPRi_padj)
cr <- cr[!duplicated(gene_name)]

## ------------------------------------------------------------
## Read rescue contrasts
## ------------------------------------------------------------

read_rescue <- function(f, dose) {

  x <- fread(f)

  x <- x[
    !is.na(gene_name) &
    gene_name != "" &
    is.finite(log2FoldChange),
    .(
      gene_name,
      rescue_log2FC = log2FoldChange,
      rescue_padj = padj
    )
  ]

  setorder(x, gene_name, rescue_padj)
  x <- x[!duplicated(gene_name)]

  x[, dose := dose]

  x
}

low  <- read_rescue(low_file,  "OHT low")
high <- read_rescue(high_file, "OHT high")

rescue <- rbindlist(
  list(low, high),
  use.names = TRUE
)

## ------------------------------------------------------------
## Merge
## ------------------------------------------------------------

z <- merge(
  rescue,
  cr,
  by = "gene_name",
  all = FALSE
)

## significance definition consistent with Figure 7:
## FDR < 0.05 and |LFC| > 1

z[
  ,
  CRISPRi_sig :=
    !is.na(CRISPRi_padj) &
    CRISPRi_padj < 0.05 &
    abs(CRISPRi_log2FC) > 1
]

z[
  ,
  rescue_sig :=
    !is.na(rescue_padj) &
    rescue_padj < 0.05 &
    abs(rescue_log2FC) > 1
]

## ------------------------------------------------------------
## Biological classification
##
## ERG loss DOWN + ERG rescue UP = rescued down program
## ERG loss UP   + ERG rescue DOWN = rescued up program
## Same direction = opposite to expected rescue
## ------------------------------------------------------------

z[
  ,
  class := fcase(
    CRISPRi_sig &
      rescue_sig &
      CRISPRi_log2FC < 0 &
      rescue_log2FC > 0,
    "ERG-loss down / rescued up",

    CRISPRi_sig &
      rescue_sig &
      CRISPRi_log2FC > 0 &
      rescue_log2FC < 0,
    "ERG-loss up / rescued down",

    CRISPRi_sig &
      rescue_sig &
      sign(CRISPRi_log2FC) ==
      sign(rescue_log2FC),
    "Same-direction significant",

    default = "Other"
  )
]

z[
  ,
  class := factor(
    class,
    levels = c(
      "Other",
      "Same-direction significant",
      "ERG-loss down / rescued up",
      "ERG-loss up / rescued down"
    )
  )
]

## ------------------------------------------------------------
## Statistics
## ------------------------------------------------------------

stats <- z[
  ,
  {
    ok <- is.finite(CRISPRi_log2FC) &
          is.finite(rescue_log2FC)

    sig_cr <- ok & CRISPRi_sig

    both <- ok &
      CRISPRi_sig &
      rescue_sig

    list(
      N_genes = sum(ok),
      Pearson_all = cor(
        CRISPRi_log2FC[ok],
        rescue_log2FC[ok],
        method = "pearson"
      ),
      Spearman_all = cor(
        CRISPRi_log2FC[ok],
        rescue_log2FC[ok],
        method = "spearman"
      ),
      N_CRISPRi_sig = sum(sig_cr),
      Pearson_CRISPRi_sig = cor(
        CRISPRi_log2FC[sig_cr],
        rescue_log2FC[sig_cr],
        method = "pearson"
      ),
      Spearman_CRISPRi_sig = cor(
        CRISPRi_log2FC[sig_cr],
        rescue_log2FC[sig_cr],
        method = "spearman"
      ),
      N_sig_both = sum(both),
      N_expected_reversal = sum(
        both &
        sign(CRISPRi_log2FC) != sign(rescue_log2FC)
      ),
      N_same_direction = sum(
        both &
        sign(CRISPRi_log2FC) == sign(rescue_log2FC)
      )
    )
  },
  by = dose
]

stats[
  ,
  reversal_fraction_sig_both :=
    N_expected_reversal / N_sig_both
]

print(stats)

fwrite(
  stats,
  file.path(
    srcdir,
    "Figure7_ERG_CRISPRi_vs_rescue_statistics.tsv"
  ),
  sep = "\t"
)

fwrite(
  z,
  file.path(
    srcdir,
    "Figure7_ERG_CRISPRi_vs_rescue_scatter.tsv.gz"
  ),
  sep = "\t"
)

## ------------------------------------------------------------
## Labels
##
## Prioritize strong expected reversals.
## Include genes already biologically relevant to Figure 7.
## ------------------------------------------------------------

candidate_genes <- c(
  "ITGA6",
  "EMP1",
  "IL6R",
  "ADGRF1",
  "GNG11",
  "ECM1",
  "PLEK",
  "CD34",
  "NRP1",
  "CTHRC1",
  "ANPEP",
  "FSCN1"
)

z[
  ,
  label := NA_character_
]

z[
  gene_name %in% candidate_genes &
    class %in% c(
      "ERG-loss down / rescued up",
      "ERG-loss up / rescued down"
    ),
  label := gene_name
]

## ------------------------------------------------------------
## Shared axes
## ------------------------------------------------------------

lim <- max(
  abs(c(
    z$CRISPRi_log2FC,
    z$rescue_log2FC
  )),
  na.rm = TRUE
)

lim <- ceiling(lim)

## ------------------------------------------------------------
## Plot
## ------------------------------------------------------------

cols <- c(
  "Other" = "grey82",
  "Same-direction significant" = "#8C8C8C",
  "ERG-loss down / rescued up" = "#3B6FB6",
  "ERG-loss up / rescued down" = "#E64B3C"
)

p <- ggplot(
  z,
  aes(
    x = CRISPRi_log2FC,
    y = rescue_log2FC
  )
) +

  ## all background genes first
  geom_point(
    data = z[class == "Other"],
    color = "grey82",
    size = 0.9,
    alpha = 0.45
  ) +

  ## same-direction significant
  geom_point(
    data = z[class == "Same-direction significant"],
    aes(color = class),
    size = 1.6,
    alpha = 0.8
  ) +

  ## expected ERG reversals ON TOP
  geom_point(
    data = z[
      class %in% c(
        "ERG-loss down / rescued up",
        "ERG-loss up / rescued down"
      )
    ],
    aes(color = class),
    size = 2.1,
    alpha = 0.95
  ) +

  geom_hline(
    yintercept = 0,
    linewidth = 0.35,
    color = "grey55"
  ) +

  geom_vline(
    xintercept = 0,
    linewidth = 0.35,
    color = "grey55"
  ) +

  ## expected rescue relationship
  geom_text_repel(
    data = z[!is.na(label)],
    aes(label = label),
    size = 3.0,
    color = "black",
    box.padding = 0.35,
    point.padding = 0.20,
    segment.color = "grey55",
    segment.size = 0.3,
    max.overlaps = Inf,
    min.segment.length = 0
  ) +

  facet_wrap(
    ~ dose,
    nrow = 1
  ) +

  scale_color_manual(
    values = cols,
    drop = FALSE
  ) +

  coord_cartesian(
    xlim = c(-lim, lim),
    ylim = c(-lim, lim)
  ) +

  labs(
    x = "ERG CRISPRi log2FC",
    y = "ERG rescue log2FC",
    color = NULL
  ) +

  theme_classic(base_size = 11) +

  theme(
    axis.text = element_text(
      color = "black"
    ),
    axis.title = element_text(
      color = "black"
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "bottom",
    legend.box = "vertical",
    panel.spacing = grid::unit(0.7, "lines"),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(
  file.path(
    outdir,
    "FigureS11B_ERG_CRISPRi_vs_restoration.pdf"
  ),
  p,
  width = 8.0,
  height = 4.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "FigureS11B_ERG_CRISPRi_vs_restoration.png"
  ),
  p,
  width = 8.0,
  height = 4.5,
  dpi = 600,
  bg = "white"
)

cat("\n===== ERG CRISPRI VS RESCUE =====\n")
print(stats)

cat("\nExpected reversal genes:\n")
print(
  z[
    class %in% c(
      "ERG-loss down / rescued up",
      "ERG-loss up / rescued down"
    )
  ][
    order(
      dose,
      CRISPRi_padj + rescue_padj
    ),
    .(
      dose,
      gene_name,
      CRISPRi_log2FC,
      CRISPRi_padj,
      rescue_log2FC,
      rescue_padj,
      class
    )
  ][1:min(.N, 50)]
)

for (dose_i in c("OHT low", "OHT high")) {

  dsub <- z[dose == dose_i]

  psub <- ggplot(
    dsub,
    aes(
      x = CRISPRi_log2FC,
      y = rescue_log2FC
    )
  ) +
    geom_point(
      data = dsub[class == "Other"],
      color = "grey82",
      size = 0.9,
      alpha = 0.45
    ) +
    geom_point(
      data = dsub[class == "Same-direction significant"],
      aes(color = class),
      size = 1.6,
      alpha = 0.8
    ) +
    geom_point(
      data = dsub[
        class %in% c(
          "ERG-loss down / rescued up",
          "ERG-loss up / rescued down"
        )
      ],
      aes(color = class),
      size = 2.1,
      alpha = 0.95
    ) +
    geom_hline(
      yintercept = 0,
      linewidth = 0.35,
      color = "grey55"
    ) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.35,
      color = "grey55"
    ) +
    geom_text_repel(
      data = dsub[!is.na(label)],
      aes(label = label),
      size = 3.0,
      color = "black",
      box.padding = 0.35,
      point.padding = 0.20,
      segment.color = "grey55",
      segment.size = 0.3,
      max.overlaps = Inf,
      min.segment.length = 0
    ) +
    scale_color_manual(
      values = cols,
      drop = FALSE
    ) +
    coord_cartesian(
      xlim = c(-lim, lim),
      ylim = c(-lim, lim)
    ) +
    labs(
      x = "ERG CRISPRi log2FC",
      y = paste0("ERG rescue log2FC (", dose_i, ")"),
      color = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      legend.position = "bottom",
      plot.margin = margin(8, 8, 8, 8)
    )

  tag <- ifelse(
    dose_i == "OHT low",
    "low",
    "high"
  )

  ggsave(
    file.path(
      outdir,
      paste0(
        "FigureS11B_ERG_CRISPRi_vs_restoration_",
        tag,
        ".pdf"
      )
    ),
    psub,
    width = 4.8,
    height = 4.8,
    device = cairo_pdf
  )

  ggsave(
    file.path(
      outdir,
      paste0(
        "FigureS11B_ERG_CRISPRi_vs_restoration_",
        tag,
        ".png"
      )
    ),
    psub,
    width = 4.8,
    height = 4.8,
    dpi = 600,
    bg = "white"
  )
}
