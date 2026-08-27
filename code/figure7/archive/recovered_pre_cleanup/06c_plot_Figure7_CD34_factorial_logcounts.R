#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

count_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_normalized_counts.tsv.gz"
)

metadata_file <- paste0(
  "data/figure7/D2MR73_ERG_rescue/",
  "D2MR73_metadata.tsv"
)

outdir <- "output/figure7/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts <- fread(count_file)
meta <- fread(metadata_file)

## ------------------------------------------------------------
## CD34 normalized counts
## ------------------------------------------------------------

sample_cols <- intersect(meta$sample_id, names(counts))

x <- counts[
  gene_name == "CD34"
]

stopifnot(nrow(x) >= 1)

## In case multiple Ensembl rows map to CD34, retain the
## highest-expressed row.
if (nrow(x) > 1) {
  x[
    ,
    mean_count__ := rowMeans(.SD, na.rm = TRUE),
    .SDcols = sample_cols
  ]
  setorder(x, -mean_count__)
  x <- x[1]
}

d <- melt(
  x,
  id.vars = c("gene_id", "gene_name", "gene_biotype"),
  measure.vars = sample_cols,
  variable.name = "sample_id",
  value.name = "normalized_count"
)

d <- merge(
  d,
  meta[
    ,
    .(
      sample_id,
      replicate,
      DOX,
      OHT,
      OHT_dose,
      condition
    )
  ],
  by = "sample_id"
)

d[
  ,
  condition_plot := fifelse(
    DOX == "no" & OHT == "no", "Control",
    fifelse(
      DOX == "yes" & OHT == "no", "DOX",
      fifelse(
        DOX == "no" & OHT_dose == "low", "OHT low",
        fifelse(
          DOX == "yes" & OHT_dose == "low", "DOX + OHT low",
          fifelse(
            DOX == "no" & OHT_dose == "high", "OHT high",
            "DOX + OHT high"
          )
        )
      )
    )
  )
]

## Arrange as matched -DOX/+DOX pairs at each OHT dose
d[
  ,
  condition_grouped := fifelse(
    DOX == "no" & OHT_dose == "none",
    "No DOX / no OHT",
    fifelse(
      DOX == "no" & OHT_dose == "low",
      "No DOX / OHT low",
      fifelse(
        DOX == "no" & OHT_dose == "high",
        "No DOX / OHT high",
        fifelse(
          DOX == "yes" & OHT_dose == "none",
          "DOX / no OHT",
          fifelse(
            DOX == "yes" & OHT_dose == "low",
            "DOX / OHT low",
            "DOX / OHT high"
          )
        )
      )
    )
  )
]

d[
  ,
  condition_grouped := factor(
    condition_grouped,
    levels = c(
      "No DOX / no OHT",
      "No DOX / OHT low",
      "No DOX / OHT high",
      "DOX / no OHT",
      "DOX / OHT low",
      "DOX / OHT high"
    )
  )
]

d[
  ,
  DOX_group := factor(
    DOX,
    levels = c(
      "no",
      "yes"
    ),
    labels = c(
      "No DOX",
      "DOX"
    )
  )
]

d[
  ,
  state := fifelse(
    condition_plot == "Control",
    "Control",
    fifelse(
      condition_plot %chin% c(
        "OHT low",
        "OHT high"
      ),
      "OHT",
      fifelse(
        condition_plot == "DOX",
        "DOX",
        "DOX + OHT"
      )
    )
  )
]

d[
  ,
  state := factor(
    state,
    levels = c(
      "Control",
      "OHT",
      "DOX",
      "DOX + OHT"
    )
  )
]

d[
  ,
  log2_count := log2(normalized_count + 1)
]

sumd <- d[
  ,
  .(
    N = .N,
    mean = mean(log2_count),
    sem = sd(log2_count) / sqrt(.N)
  ),
  by = .(
    condition_grouped,
    DOX_group
  )
]

## ------------------------------------------------------------
## Plot
## ------------------------------------------------------------

p <- ggplot(
  sumd,
  aes(
    x = condition_grouped,
    y = mean,
    fill = DOX_group
  )
) +
  geom_col(
    width = 0.72,
    colour = "black",
    linewidth = 0.7
  ) +
  geom_errorbar(
    aes(
      ymin = mean - sem,
      ymax = mean + sem
    ),
    width = 0.14,
    linewidth = 0.65
  ) +
  geom_point(
    data = d,
    aes(
      x = condition_grouped,
      y = log2_count,
      fill = DOX_group
    ),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0.07,
      height = 0,
      seed = 1
    ),
    shape = 21,
    size = 2.5,
    stroke = 0.6,
    colour = "black"
  ) +
  geom_vline(
    xintercept = 3.5,
    linetype = "dashed",
    colour = "grey60",
    linewidth = 0.5
  ) +

  scale_fill_manual(
    values = c(
      "No DOX" = "#BDBDBD",
      "DOX" = "#5B3C88"
    ),
    drop = FALSE
  ) +

  labs(
    title = "CD34",
    subtitle = "CD34 expression across DOX and OHT conditions",
    x = NULL,
    y = expression(log[2]*"(normalized count + 1)")
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),
    axis.line = element_blank(),
    axis.text = element_text(colour = "black"),
    axis.text.x = element_text(
      angle = 40,
      hjust = 1
    ),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 11
    ),

    legend.position = "bottom",
    legend.title = element_blank()
  )

ggsave(
  file.path(
    outdir,
    "Figure7_06c_CD34_factorial_logcounts.pdf"
  ),
  p,
  width = 5.2,
  height = 4.4,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_06c_CD34_factorial_logcounts.png"
  ),
  p,
  width = 5.2,
  height = 4.4,
  dpi = 400,
  bg = "white"
)

fwrite(
  d,
  file.path(
    outdir,
    "Figure7_06c_CD34_factorial_logcounts_source_data.tsv"
  ),
  sep = "\t"
)

cat("\n===== CD34 COUNTS =====\n")
print(d[
  order(condition_plot, replicate),
  .(
    condition_plot,
    replicate,
    normalized_count,
    log2_count
  )
])

cat("\n===== CD34 SUMMARY =====\n")
print(sumd)

cat("\n06c CD34 factorial log-count plot complete.\n")
