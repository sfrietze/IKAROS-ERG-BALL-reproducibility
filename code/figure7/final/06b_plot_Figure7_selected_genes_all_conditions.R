#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

## Inputs / outputs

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

genes <- c(
  "CDHR3",
  "IGLC2",
  "IGLC1",
  "SPON2",
  "RASSF4",
  "EMP1",
  "POU2F2",
  "CD34"
)

## Read normalized counts

counts <- fread(count_file)
meta   <- fread(metadata_file)

sample_cols <- intersect(
  meta$sample_id,
  names(counts)
)

stopifnot(length(sample_cols) == nrow(meta))

## Extract genes

d <- counts[
  gene_name %chin% genes
]

cat("\n===== REQUESTED GENES FOUND =====\n")
print(sort(unique(d$gene_name)))

missing_genes <- setdiff(
  genes,
  unique(d$gene_name)
)

if (length(missing_genes) > 0) {
  cat(
    "\nWARNING: genes not found:\n",
    paste(missing_genes, collapse = ", "),
    "\n"
  )
}

## If duplicate gene symbols exist, use the row with greatest
## mean normalized expression across the 18 samples.
if (anyDuplicated(d$gene_name)) {

  d[
    ,
    mean_expression__ :=
      rowMeans(.SD, na.rm = TRUE),
    .SDcols = sample_cols
  ]

  setorder(
    d,
    gene_name,
    -mean_expression__
  )

  d <- unique(
    d,
    by = "gene_name"
  )

  d[, mean_expression__ := NULL]
}

## Long format

long <- melt(
  d,
  id.vars = c(
    "gene_id",
    "gene_name",
    "gene_biotype"
  ),
  measure.vars = sample_cols,
  variable.name = "sample_id",
  value.name = "normalized_count"
)

long <- merge(
  long,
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
  by = "sample_id",
  all.x = TRUE,
  sort = FALSE
)

stopifnot(!anyNA(long$condition))

## Explicit experimental condition labels

long[
  ,
  plot_condition := fifelse(
    DOX == "no" & OHT == "no",
    "Control",
    fifelse(
      DOX == "no" & OHT_dose == "low",
      "OHT low",
      fifelse(
        DOX == "no" & OHT_dose == "high",
        "OHT high",
        fifelse(
          DOX == "yes" & OHT == "no",
          "DOX",
          fifelse(
            DOX == "yes" & OHT_dose == "low",
            "DOX + OHT low",
            "DOX + OHT high"
          )
        )
      )
    )
  )
]

condition_levels <- c(
  "Control",
  "OHT low",
  "OHT high",
  "DOX",
  "DOX + OHT low",
  "DOX + OHT high"
)

long[
  ,
  plot_condition := factor(
    plot_condition,
    levels = condition_levels
  )
]

long[
  ,
  gene_name := factor(
    gene_name,
    levels = genes
  )
]

## Mean +/- SEM

summary_dt <- long[
  ,
  .(
    N = sum(!is.na(normalized_count)),
    mean_normalized_count =
      mean(normalized_count, na.rm = TRUE),
    sd =
      sd(normalized_count, na.rm = TRUE),
    sem =
      sd(normalized_count, na.rm = TRUE) /
      sqrt(sum(!is.na(normalized_count)))
  ),
  by = .(
    gene_name,
    plot_condition
  )
]

cat("\n===== NORMALIZED COUNT SUMMARY =====\n")
print(summary_dt)

## Source data

fwrite(
  long,
  file.path(
    outdir,
    "Figure7_06b_selected_genes_all_conditions_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    outdir,
    "Figure7_06b_selected_genes_all_conditions_summary.tsv"
  ),
  sep = "\t"
)

## Plot
##
## Bars = mean normalized counts
## Error bars = SEM
## Points = individual biological replicates

p <- ggplot(
  summary_dt,
  aes(
    x = plot_condition,
    y = mean_normalized_count
  )
) +

  geom_col(
    width = 0.70,
    fill = "white",
    colour = "black",
    linewidth = 0.65
  ) +

  geom_errorbar(
    aes(
      ymin = pmax(
        0,
        mean_normalized_count - sem
      ),
      ymax = mean_normalized_count + sem
    ),
    width = 0.18,
    linewidth = 0.65
  ) +

  geom_point(
    data = long,
    aes(
      x = plot_condition,
      y = normalized_count
    ),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0.09,
      height = 0,
      seed = 1
    ),
    shape = 21,
    size = 2.1,
    stroke = 0.55,
    fill = "white",
    colour = "black"
  ) +

  facet_wrap(
    ~gene_name,
    ncol = 4,
    scales = "free_y"
  ) +

  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.08)
    )
  ) +

  labs(
    title =
      "Selected target expression across ERG induction/rescue conditions",
    x = NULL,
    y = "Normalized RNA-seq counts"
  ) +

  theme_classic(
    base_size = 11
  ) +

  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),

    axis.line = element_blank(),

    axis.text = element_text(
      colour = "black"
    ),

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 8.5
    ),

    axis.title.y = element_text(
      colour = "black"
    ),

    strip.background = element_rect(
      fill = "grey90",
      colour = "black",
      linewidth = 0.7
    ),

    strip.text = element_text(
      face = "bold",
      size = 11
    ),

    plot.title = element_text(
      face = "bold",
      size = 14
    ),

    panel.spacing = grid::unit(
      0.7,
      "lines"
    )
  )

## Export

ggsave(
  file.path(
    outdir,
    "Figure7_06b_selected_genes_all_conditions.pdf"
  ),
  p,
  width = 10.5,
  height = 6.8,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_06b_selected_genes_all_conditions.png"
  ),
  p,
  width = 10.5,
  height = 6.8,
  dpi = 400,
  bg = "white"
)

cat(
  "\n06b all-condition selected-gene plot complete.\n"
)
