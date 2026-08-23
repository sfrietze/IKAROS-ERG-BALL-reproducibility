#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

counts_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_normalized_counts.tsv.gz"
)

metadata_file <- paste0(
  "data/figure7/D2MR73_ERG_rescue/",
  "D2MR73_metadata.tsv"
)

outdir <- "output/figure7/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts <- fread(counts_file)
meta <- fread(metadata_file)

genes <- c(
  "ITGA6",
  "CD34",
  "IL6R",
  "NRP1"
)

d <- counts[
  gene_name %chin% genes
]

stopifnot(
  all(genes %in% d$gene_name),
  all(meta$sample_id %in% names(d))
)

long <- melt(
  d[
    ,
    c(
      "gene_name",
      meta$sample_id
    ),
    with = FALSE
  ],
  id.vars = "gene_name",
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
  all.x = TRUE
)

long[
  ,
  gene_name := factor(
    gene_name,
    levels = genes
  )
]

make_summary <- function(dt) {
  dt[
    ,
    .(
      N = .N,
      mean_normalized_count =
        mean(normalized_count, na.rm = TRUE),
      sem =
        sd(normalized_count, na.rm = TRUE) /
        sqrt(.N)
    ),
    by = .(
      gene_name,
      condition_label
    )
  ]
}

make_plot <- function(
  plot_dt,
  summary_dt,
  title_text,
  outfile_stub,
  width
) {

  p <- ggplot() +

    geom_line(
      data = summary_dt,
      aes(
        x = condition_label,
        y = mean_normalized_count,
        group = gene_name
      ),
      colour = "black",
      linewidth = 0.8
    ) +

    geom_errorbar(
      data = summary_dt,
      aes(
        x = condition_label,
        ymin = mean_normalized_count - sem,
        ymax = mean_normalized_count + sem
      ),
      width = 0.08,
      linewidth = 0.65,
      colour = "black"
    ) +

    geom_point(
      data = plot_dt,
      aes(
        x = condition_label,
        y = normalized_count
      ),
      position = position_jitter(
        width = 0.06,
        height = 0
      ),
      size = 2.3,
      shape = 21,
      fill = "#6BA3D6",
      colour = "#6BA3D6",
      stroke = 0.6
    ) +

    geom_point(
      data = summary_dt,
      aes(
        x = condition_label,
        y = mean_normalized_count
      ),
      size = 3.4,
      shape = 21,
      fill = "#3C78B5",
      colour = "black",
      stroke = 0.9
    ) +

    facet_wrap(
      ~gene_name,
      nrow = 1,
      scales = "free_y"
    ) +

    labs(
      title = title_text,
      x = NULL,
      y = "Normalized RNA-seq counts"
    ) +

    theme_classic(base_size = 12) +

    theme(
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.8
      ),

      axis.line = element_blank(),

      axis.text = element_text(
        colour = "black"
      ),

      axis.text.x = element_text(
        angle = 35,
        hjust = 1,
        vjust = 1
      ),

      axis.title = element_text(
        colour = "black"
      ),

      strip.background = element_rect(
        fill = "grey85",
        colour = "black",
        linewidth = 0.8
      ),

      strip.text = element_text(
        face = "bold",
        colour = "black",
        size = 11
      ),

      plot.title = element_text(
        face = "bold",
        size = 14
      ),

      plot.margin = margin(
        8,
        8,
        14,
        8
      )
    )

  ggsave(
    file.path(
      outdir,
      paste0(outfile_stub, ".pdf")
    ),
    p,
    width = width,
    height = 3.9,
    device = cairo_pdf
  )

  ggsave(
    file.path(
      outdir,
      paste0(outfile_stub, ".png")
    ),
    p,
    width = width,
    height = 3.9,
    dpi = 400,
    bg = "white"
  )

  invisible(p)
}

## 06a FOCUSED VERSION

focused <- copy(long)[
  condition %chin% c(
    "DOX",
    "DOX_OHT_low",
    "DOX_OHT_high"
  )
]

focused[
  ,
  condition_label := factor(
    condition,
    levels = c(
      "DOX",
      "DOX_OHT_low",
      "DOX_OHT_high"
    ),
    labels = c(
      "DOX",
      "DOX + OHT low",
      "DOX + OHT high"
    )
  )
]

focused_summary <- make_summary(focused)

cat("\n===== FOCUSED CONDITIONS =====\n")
print(
  focused[
    order(
      gene_name,
      condition_label,
      replicate
    )
  ]
)

cat("\n===== FOCUSED SUMMARY =====\n")
print(focused_summary)

make_plot(
  focused,
  focused_summary,
  title_text =
    "ERG-induction conditions increase expression of representative targets",
  outfile_stub =
    "Figure7_06a_selected_genes_focused",
  width = 7.8
)

fwrite(
  focused,
  file.path(
    outdir,
    "Figure7_06a_selected_genes_focused_counts.tsv"
  ),
  sep = "\t"
)

fwrite(
  focused_summary,
  file.path(
    outdir,
    "Figure7_06a_selected_genes_focused_summary.tsv"
  ),
  sep = "\t"
)

## 06b FULL FACTORIAL VERSION

full <- copy(long)

full[
  ,
  condition_label := factor(
    condition,
    levels = c(
      "control",
      "DOX",
      "OHT_low",
      "DOX_OHT_low",
      "OHT_high",
      "DOX_OHT_high"
    ),
    labels = c(
      "Control",
      "DOX",
      "OHT low",
      "DOX + OHT low",
      "OHT high",
      "DOX + OHT high"
    )
  )
]

full_summary <- make_summary(full)

## Factorial pairings:
## Control vs DOX
## OHT low vs DOX + OHT low
## OHT high vs DOX + OHT high

full_pair_lines <- rbindlist(
  list(
    full_summary[
      condition_label %in% c("Control", "DOX")
    ][
      ,
      pair := "no_OHT"
    ],

    full_summary[
      condition_label %in% c("OHT low", "DOX + OHT low")
    ][
      ,
      pair := "low_OHT"
    ],

    full_summary[
      condition_label %in% c("OHT high", "DOX + OHT high")
    ][
      ,
      pair := "high_OHT"
    ]
  )
)

cat("\n===== FULL FACTORIAL CONDITIONS =====\n")
print(
  full[
    order(
      gene_name,
      condition_label,
      replicate
    )
  ]
)

cat("\n===== FULL FACTORIAL SUMMARY =====\n")
print(full_summary)

p_full <- ggplot() +

  ## connect only matched factorial pairs
  geom_line(
    data = full_pair_lines,
    aes(
      x = condition_label,
      y = mean_normalized_count,
      group = interaction(gene_name, pair)
    ),
    colour = "black",
    linewidth = 0.8
  ) +

  geom_errorbar(
    data = full_summary,
    aes(
      x = condition_label,
      ymin = mean_normalized_count - sem,
      ymax = mean_normalized_count + sem
    ),
    width = 0.08,
    linewidth = 0.65,
    colour = "black"
  ) +

  geom_point(
    data = full,
    aes(
      x = condition_label,
      y = normalized_count
    ),
    position = position_jitter(
      width = 0.06,
      height = 0
    ),
    size = 2.3,
    shape = 21,
    fill = "#6BA3D6",
    colour = "#6BA3D6",
    stroke = 0.6
  ) +

  geom_point(
    data = full_summary,
    aes(
      x = condition_label,
      y = mean_normalized_count
    ),
    size = 3.4,
    shape = 21,
    fill = "#3C78B5",
    colour = "black",
    stroke = 0.9
  ) +

  facet_wrap(
    ~gene_name,
    nrow = 1,
    scales = "free_y"
  ) +

  labs(
    title =
      "Representative target expression across the full ERG-induction experiment",
    x = NULL,
    y = "Normalized RNA-seq counts"
  ) +

  theme_classic(base_size = 12) +

  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    ),
    axis.line = element_blank(),
    axis.text = element_text(
      colour = "black"
    ),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      vjust = 1
    ),
    axis.title = element_text(
      colour = "black"
    ),
    strip.background = element_rect(
      fill = "grey85",
      colour = "black",
      linewidth = 0.8
    ),
    strip.text = element_text(
      face = "bold",
      colour = "black",
      size = 11
    ),
    plot.title = element_text(
      face = "bold",
      size = 14
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7_06b_selected_genes_full_factorial.pdf"
  ),
  p_full,
  width = 10.0,
  height = 3.9,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_06b_selected_genes_full_factorial.png"
  ),
  p_full,
  width = 10.0,
  height = 3.9,
  dpi = 400,
  bg = "white"
)

fwrite(
  full,
  file.path(
    outdir,
    "Figure7_06b_selected_genes_full_factorial_counts.tsv"
  ),
  sep = "\t"
)

fwrite(
  full_summary,
  file.path(
    outdir,
    "Figure7_06b_selected_genes_full_factorial_summary.tsv"
  ),
  sep = "\t"
)

cat("\n06a focused and 06b full-factorial plots complete.\n")
