#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/supplemental_tables/Table_S12_ERG_rescue_pathways.tsv.gz"
outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

x <- fread(infile)

x <- x[significant_high_reversal == TRUE]

x[
  ,
  rescue_group := fifelse(
    significant_low_reversal == TRUE,
    "Both doses",
    "High dose"
  )
]

x[
  ,
  pathway_label := gsub(
    "^(HALLMARK|REACTOME|KEGG|WP|PID)_",
    "",
    pathway
  )
]

x[, pathway_label := gsub("_", " ", pathway_label)]

mat <- as.matrix(
  x[
    ,
    .(
      IK1_NES,
      rescue_low_NES,
      rescue_high_NES
    )
  ]
)

rownames(mat) <- x$pathway

mat_scaled <- t(scale(t(mat)))

mat_scaled[!is.finite(mat_scaled)] <- 0

hc <- hclust(
  dist(mat_scaled),
  method = "ward.D2"
)

pathway_order <- rownames(mat_scaled)[hc$order]

long <- rbindlist(
  list(
    x[
      ,
      .(
        pathway,
        pathway_label,
        rescue_group,
        condition = "IK1",
        NES = IK1_NES,
        FDR = IK1_padj
      )
    ],
    x[
      ,
      .(
        pathway,
        pathway_label,
        rescue_group,
        condition = "ERG low",
        NES = rescue_low_NES,
        FDR = rescue_low_padj
      )
    ],
    x[
      ,
      .(
        pathway,
        pathway_label,
        rescue_group,
        condition = "ERG high",
        NES = rescue_high_NES,
        FDR = rescue_high_padj
      )
    ]
  )
)

label_map <- unique(
  x[, .(pathway, pathway_label)]
)

ordered_labels <- label_map[
  match(pathway_order, pathway),
  pathway_label
]

long[
  ,
  pathway_label := factor(
    pathway_label,
    levels = rev(ordered_labels)
  )
]

long[
  ,
  condition := factor(
    condition,
    levels = c(
      "IK1",
      "ERG low",
      "ERG high"
    )
  )
]

long[
  ,
  logFDR := pmin(
    -log10(pmax(FDR, 1e-50)),
    15
  )
]

long[
  ,
  significant := !is.na(FDR) & FDR < 0.05
]

fwrite(
  long,
  file.path(
    srcdir,
    "Figure7_ERG_rescue_pathway_reversal_dotplot.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  long,
  aes(
    x = condition,
    y = pathway_label
  )
) +
  geom_point(
    aes(
      size = logFDR,
      fill = NES
    ),
    shape = 21,
    color = "black",
    stroke = 0.35
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D94841",
    midpoint = 0,
    limits = c(
      -max(abs(long$NES), na.rm = TRUE),
       max(abs(long$NES), na.rm = TRUE)
    ),
    name = "NES"
  ) +
  scale_size_continuous(
    range = c(1.8, 6.2),
    breaks = c(2, 5, 10, 15),
    name = expression(-log[10]("FDR"))
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5,
      size = 11,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 8.5,
      color = "black"
    ),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.7
    ),
    panel.grid.major = element_line(
      color = "grey90",
      linewidth = 0.35
    ),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    plot.margin = margin(6, 6, 6, 6)
  )

ggsave(
  file.path(
    outdir,
    "Figure7F_ERG_rescue_pathway_reversal_dotplot.pdf"
  ),
  p,
  width = 6.4,
  height = 7.4,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7F_ERG_rescue_pathway_reversal_dotplot.png"
  ),
  p,
  width = 6.4,
  height = 7.4,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat("Pathways plotted:", uniqueN(long$pathway), "\n")
cat(
  "Both-dose:",
  uniqueN(long[rescue_group == "Both doses", pathway]),
  "\n"
)
cat(
  "High-dose only:",
  uniqueN(long[rescue_group == "High dose", pathway]),
  "\n"
)
