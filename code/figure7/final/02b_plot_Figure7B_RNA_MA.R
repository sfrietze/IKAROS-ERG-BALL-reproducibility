#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

src <- "output/figure7/final/source_data"
out <- "output/figure7/final"

x <- fread(
  file.path(
    src,
    "Figure7C_RNA_differential_loop_MA.tsv"
  )
)

rank <- fread(
  file.path(
    src,
    "Figure7B_ranked_differential_domains.tsv"
  )
)

stopifnot(
  all(
    c(
      "gene",
      "baseMean",
      "log2FC_deg",
      "padj",
      "Loop_status"
    ) %in% names(x)
  )
)

rank_genes <- unique(
  rank[
    !is.na(locus_label) &
    locus_label != "",
    locus_label
  ]
)

rank_genes <- unique(
  rank[
    !is.na(locus_label) &
    locus_label != "",
    locus_label
  ]
)

additional_genes <- c(
  "MS4A1",
  "MRC1",
  "CCDC26",
  "CCND2",
  "MYC",
  "PVT1",
  "KLF2",
  "BHLHE40",
  "BCL11A",
  "CEBPA",
  "WT1",
  "IL2RA",
  "CCR7",
  "CSF1R",
  "TIFAB"
)

label_genes <- unique(
  c(
    rank_genes,
    additional_genes
  )
)

label_genes <- intersect(
  label_genes,
  x$gene
)

x[
  ,
  label := fifelse(
    gene %chin% label_genes &
    Loop_status %chin% c(
      "Loss",
      "Gain",
      "Mixed"
    ),
    gene,
    NA_character_
  )
]

x[
  ,
  Loop_status := factor(
    Loop_status,
    levels = c(
      "Loss",
      "Gain",
      "Mixed",
      "Other"
    )
  )
]

p <- ggplot(
  x,
  aes(
    x = log10(baseMean + 1),
    y = log2FC_deg
  )
) +
  geom_point(
    data = x[
      Loop_status == "Other"
    ],
    color = "grey85",
    alpha = 0.55,
    size = 0.8
  ) +
  geom_point(
    data = x[
      Loop_status == "Mixed"
    ],
    color = "grey45",
    alpha = 0.85,
    size = 1.35
  ) +
  geom_point(
    data = x[
      Loop_status == "Gain" &
      log2FC_deg < 0
    ],
    color = "#E41A1C",
    alpha = 0.9,
    size = 1.35
  ) +
  geom_point(
    data = x[
      Loop_status == "Loss" &
      log2FC_deg >= 0
    ],
    color = "#377EB8",
    alpha = 0.9,
    size = 1.35
  ) +
  geom_point(
    data = x[
      Loop_status == "Gain" &
      log2FC_deg >= 0
    ],
    color = "#E41A1C",
    alpha = 0.9,
    size = 1.35
  ) +
  geom_point(
    data = x[
      Loop_status == "Loss" &
      log2FC_deg < 0
    ],
    color = "#377EB8",
    alpha = 0.9,
    size = 1.35
  ) +
  geom_text_repel(
    data = x[
      !is.na(label)
    ],
    aes(
      label = label
    ),
    color = "black",
    size = 3.5,
    fontface = "italic",
    box.padding = 0.35,
    point.padding = 0.2,
    min.segment.length = 0,
    max.overlaps = Inf,
    segment.size = 0.25,
    seed = 1
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.35,
    color = "grey40"
  ) +
  coord_cartesian(
    ylim = c(
      -10,
      10
    )
  ) +
  labs(
    x = expression(
      log[10] * "(mean RNA expression + 1)"
    ),
    y = expression(
      "RNA log"[2] * " fold change (IK1 vs CON)"
    )
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "none",
    axis.text = element_text(
      color = "black"
    )
  )

ggsave(
  file.path(
    out,
    "Figure7B_RNA_differential_loop_MA.pdf"
  ),
  p,
  width = 5.7,
  height = 5.2,
  device = cairo_pdf
)

fwrite(
  x,
  file.path(
    src,
    "Figure7B_RNA_differential_loop_MA.tsv"
  ),
  sep = "\t"
)

fwrite(
  x[
    !is.na(label),
    .(
      gene,
      Loop_status,
      log2FC_deg,
      padj,
      n_diff_loops,
      n_loss,
      n_gain
    )
  ],
  file.path(
    src,
    "Figure7B_RNA_MA_label_genes.tsv"
  ),
  sep = "\t"
)

cat("Main-figure labels:", length(label_genes), "\n")
