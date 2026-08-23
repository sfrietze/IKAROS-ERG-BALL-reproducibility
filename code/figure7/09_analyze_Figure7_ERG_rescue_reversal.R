#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

src <- "output/figure7/source_data"
figdir <- "output/figure7/figures"

dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

read_de <- function(name) {
  fread(
    file.path(
      src,
      paste0(
        "Figure7_ERG_rescue_DESeq2_",
        name,
        ".tsv.gz"
      )
    )
  )
}

dox <- read_de("DOX_vs_control")
oht_low <- read_de("OHT_low_vs_control")
oht_high <- read_de("OHT_high_vs_control")
rescue_low <- read_de("DOX_OHT_low_vs_DOX")
rescue_high <- read_de("DOX_OHT_high_vs_DOX")

int_low <- fread(
  file.path(
    src,
    "Figure7_ERG_rescue_interaction_low.tsv.gz"
  )
)

int_high <- fread(
  file.path(
    src,
    "Figure7_ERG_rescue_interaction_high.tsv.gz"
  )
)

z <- dox[
  ,
  .(
    gene_id,
    gene_name,
    gene_biotype,
    DOX_log2FC = log2FoldChange,
    DOX_padj = padj,
    DOX_significant = significant
  )
]

z <- merge(
  z,
  oht_low[
    ,
    .(
      gene_id,
      OHT_low_log2FC = log2FoldChange,
      OHT_low_padj = padj
    )
  ],
  by = "gene_id",
  all.x = TRUE
)

z <- merge(
  z,
  oht_high[
    ,
    .(
      gene_id,
      OHT_high_log2FC = log2FoldChange,
      OHT_high_padj = padj
    )
  ],
  by = "gene_id",
  all.x = TRUE
)

z <- merge(
  z,
  rescue_low[
    ,
    .(
      gene_id,
      rescue_low_log2FC = log2FoldChange,
      rescue_low_padj = padj
    )
  ],
  by = "gene_id",
  all.x = TRUE
)

z <- merge(
  z,
  rescue_high[
    ,
    .(
      gene_id,
      rescue_high_log2FC = log2FoldChange,
      rescue_high_padj = padj
    )
  ],
  by = "gene_id",
  all.x = TRUE
)

z <- merge(
  z,
  int_low[
    ,
    .(
      gene_id,
      interaction_low_log2FC = log2FoldChange,
      interaction_low_padj = padj
    )
  ],
  by = "gene_id",
  all.x = TRUE
)

z <- merge(
  z,
  int_high[
    ,
    .(
      gene_id,
      interaction_high_log2FC = log2FoldChange,
      interaction_high_padj = padj
    )
  ],
  by = "gene_id",
  all.x = TRUE
)

z[
  ,
  reversed_low :=
    DOX_significant &
    sign(DOX_log2FC) != sign(rescue_low_log2FC)
]

z[
  ,
  reversed_high :=
    DOX_significant &
    sign(DOX_log2FC) != sign(rescue_high_log2FC)
]

z[
  ,
  reversed_both :=
    reversed_low &
    reversed_high
]

z[
  ,
  interaction_supported_low :=
    reversed_low &
    !is.na(interaction_low_padj) &
    interaction_low_padj < 0.05 &
    sign(interaction_low_log2FC) ==
      sign(rescue_low_log2FC)
]

z[
  ,
  interaction_supported_high :=
    reversed_high &
    !is.na(interaction_high_padj) &
    interaction_high_padj < 0.05 &
    sign(interaction_high_log2FC) ==
      sign(rescue_high_log2FC)
]

z[
  ,
  low_reversal_fraction :=
    -rescue_low_log2FC / DOX_log2FC
]

z[
  ,
  high_reversal_fraction :=
    -rescue_high_log2FC / DOX_log2FC
]

fwrite(
  z,
  file.path(
    src,
    "Figure7_ERG_rescue_reversal_all_genes.tsv.gz"
  ),
  sep = "\t"
)

ik1 <- z[
  DOX_significant == TRUE
]

z[
  ,
  rescue_significant_low :=
    !is.na(rescue_low_padj) &
    rescue_low_padj < 0.05 &
    abs(rescue_low_log2FC) > 1
]

z[
  ,
  rescue_significant_high :=
    !is.na(rescue_high_padj) &
    rescue_high_padj < 0.05 &
    abs(rescue_high_log2FC) > 1
]

z[
  ,
  reversed_significant_low :=
    reversed_low &
    rescue_significant_low
]

z[
  ,
  reversed_significant_high :=
    reversed_high &
    rescue_significant_high
]

summary_dt <- data.table(
  metric = c(
    "IK1_DEGs",
    "IK1_up",
    "IK1_down",
    "reversed_low",
    "reversed_high",
    "reversed_both",
    "rescue_significant_low",
    "rescue_significant_high",
    "reversed_significant_low",
    "reversed_significant_high",
    "interaction_supported_low",
    "interaction_supported_high"
  ),
  value = c(
    nrow(ik1),
    sum(ik1$DOX_log2FC > 1),
    sum(ik1$DOX_log2FC < -1),
    sum(ik1$reversed_low, na.rm = TRUE),
    sum(ik1$reversed_high, na.rm = TRUE),
    sum(ik1$reversed_both, na.rm = TRUE),
    sum(ik1$rescue_significant_low, na.rm = TRUE),
    sum(ik1$rescue_significant_high, na.rm = TRUE),
    sum(ik1$reversed_significant_low, na.rm = TRUE),
    sum(ik1$reversed_significant_high, na.rm = TRUE),
    sum(ik1$interaction_supported_low, na.rm = TRUE),
    sum(ik1$interaction_supported_high, na.rm = TRUE)
  )
)

fwrite(
  summary_dt,
  file.path(
    src,
    "Figure7_ERG_rescue_reversal_summary.tsv"
  ),
  sep = "\t"
)

cor_dt <- data.table(
  comparison = c(
    "DOX_vs_low_rescue",
    "DOX_vs_high_rescue"
  ),
  Pearson_r = c(
    cor(
      ik1$DOX_log2FC,
      ik1$rescue_low_log2FC,
      use = "complete.obs",
      method = "pearson"
    ),
    cor(
      ik1$DOX_log2FC,
      ik1$rescue_high_log2FC,
      use = "complete.obs",
      method = "pearson"
    )
  ),
  Spearman_rho = c(
    cor(
      ik1$DOX_log2FC,
      ik1$rescue_low_log2FC,
      use = "complete.obs",
      method = "spearman"
    ),
    cor(
      ik1$DOX_log2FC,
      ik1$rescue_high_log2FC,
      use = "complete.obs",
      method = "spearman"
    )
  )
)

fwrite(
  cor_dt,
  file.path(
    src,
    "Figure7_ERG_rescue_reversal_correlations.tsv"
  ),
  sep = "\t"
)

plot_one <- function(yvar, label, filename) {

  d <- copy(ik1)

  d[
    ,
    label_gene := fifelse(
      gene_name %in% c(
        "ERG",
        "IKZF1"
      ),
      gene_name,
      NA_character_
    )
  ]

  r <- cor(
    d$DOX_log2FC,
    d[[yvar]],
    use = "complete.obs",
    method = "pearson"
  )

  p <- ggplot(
    d,
    aes(
      x = DOX_log2FC,
      y = .data[[yvar]]
    )
  ) +
    geom_hline(
      yintercept = 0,
      linewidth = 0.4
    ) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.4
    ) +
    geom_point(
      size = 1.7
    ) +
    labs(
      x = "IK1 effect: DOX vs control log2FC",
      y = label,
      subtitle = sprintf(
        "Pearson r = %.3f",
        r
      )
    ) +
    theme_classic(
      base_size = 11
    )

  ggsave(
    file.path(
      figdir,
      paste0(filename, ".pdf")
    ),
    p,
    width = 5.2,
    height = 4.8,
    device = cairo_pdf
  )

  ggsave(
    file.path(
      figdir,
      paste0(filename, ".png")
    ),
    p,
    width = 5.2,
    height = 4.8,
    dpi = 300
  )
}

plot_one(
  "rescue_low_log2FC",
  "ERG rescue effect: DOX + OHT low vs DOX log2FC",
  "Figure7_ERG_rescue_low_reversal"
)

plot_one(
  "rescue_high_log2FC",
  "ERG rescue effect: DOX + OHT high vs DOX log2FC",
  "Figure7_ERG_rescue_high_reversal"
)

cat("\n===== ERG RESCUE REVERSAL SUMMARY =====\n")
print(summary_dt)

cat("\n===== REVERSAL CORRELATIONS =====\n")
print(cor_dt)

cat("\n===== ERG =====\n")
print(
  z[
    gene_name == "ERG",
    .(
      gene_name,
      DOX_log2FC,
      rescue_low_log2FC,
      rescue_high_log2FC,
      interaction_low_log2FC,
      interaction_high_log2FC,
      reversed_low,
      reversed_high
    )
  ]
)

cat("\nRescue reversal analysis complete.\n")
