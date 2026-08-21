#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/supplemental_tables/Table_S10_enhancer_anchor_statistics.tsv"
outdir <- "output/supplemental_figures/figure6"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(infile))

x <- fread(infile)

# Order shown in forest plot

x[, label := fifelse(
  assay == "ATAC-seq",
  paste0("ATAC-seq: ", state),
  paste0(assay, ": ", state)
)]

display_order <- c(
  "ATAC-seq: Closed",
  "ATAC-seq: Open",
  "IKAROS: CON-specific",
  "IKAROS: Shared",
  "IKAROS: IK1-specific",
  "ERG: CON-specific",
  "ERG: Shared",
  "ERG: IK1-specific",
  "CTCF: CON-specific",
  "CTCF: Shared",
  "CTCF: IK1-specific"
)

x <- x[label %chin% display_order]

# Recompute Fisher OR + exact 95% CI from Table S10 counts

res <- rbindlist(lapply(seq_len(nrow(x)), function(i) {

  z <- x[i]

  tab <- matrix(
    c(
      z$loss_n,
      z$loss_total - z$loss_n,
      z$gain_n,
      z$gain_total - z$gain_n
    ),
    nrow = 2,
    byrow = TRUE
  )

  ft <- fisher.test(tab)

  data.table(
    assay = z$assay,
    state = z$state,
    label = z$label,

    loss_n = z$loss_n,
    loss_total = z$loss_total,
    loss_percent = z$loss_percent,

    gain_n = z$gain_n,
    gain_total = z$gain_total,
    gain_percent = z$gain_percent,

    OR = unname(ft$estimate),
    CI_low = unname(ft$conf.int[1]),
    CI_high = unname(ft$conf.int[2]),

    pvalue = z$pvalue,
    FDR = z$FDR
  )
}))

# Plot handling
#
# x-axis displayed from OR 0.05 to 30.
# Infinite estimate / upper CI is clipped with arrow.

XMIN <- 0.05
XMAX <- 30

res[, plot_OR := pmin(pmax(OR, XMIN), XMAX)]
res[, plot_low := pmax(CI_low, XMIN)]
res[, plot_high := pmin(CI_high, XMAX)]

res[, clipped_right :=
      is.infinite(OR) |
      is.infinite(CI_high) |
      CI_high > XMAX]

res[, clipped_left :=
      CI_low < XMIN]

res[, fdr_label := fifelse(
  FDR < 0.001,
  "FDR < 0.001",
  sprintf("FDR = %.3f", FDR)
)]

res[, label := factor(
  label,
  levels = rev(display_order)
)]

# assay grouping colors
assay_cols <- c(
  "ATAC-seq" = "#555555",
  "IKAROS"   = "#2166AC",
  "ERG"      = "#D73027",
  "CTCF"     = "#333333"
)

p <- ggplot(
  res,
  aes(
    x = plot_OR,
    y = label,
    color = assay
  )
) +

  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey55"
  ) +

  geom_segment(
    aes(
      x = plot_low,
      xend = plot_high,
      yend = label
    ),
    linewidth = 0.65
  ) +

  geom_point(
    size = 2.8
  ) +

  # right-clipped CI / infinite OR
  geom_segment(
    data = res[clipped_right == TRUE],
    aes(
      x = pmin(plot_high, XMAX / 1.08),
      xend = XMAX,
      y = label,
      yend = label
    ),
    inherit.aes = FALSE,
    arrow = arrow(
      length = unit(0.08, "inches"),
      type = "closed"
    ),
    linewidth = 0.65,
    color = "black"
  ) +

  geom_text(
    aes(
      x = 42,
      y = label,
      label = fdr_label
    ),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.0,
    color = "black"
  ) +

  scale_x_log10(
    limits = c(XMIN, 80),
    breaks = c(
      0.05, 0.1, 0.25, 0.5,
      1, 2, 5, 10, 30
    ),
    labels = c(
      "0.05", "0.1", "0.25", "0.5",
      "1", "2", "5", "10", "30"
    )
  ) +

  scale_color_manual(
    values = assay_cols,
    guide = "none"
  ) +

  annotate(
    "text",
    x = 42,
    y = length(display_order) + 0.7,
    label = "FDR",
    hjust = 0,
    fontface = "bold",
    size = 3.2
  ) +

  labs(
    x = "Odds ratio (Loss vs Gain)",
    y = NULL
  ) +

  theme_classic(base_size = 10) +

  theme(
    axis.text.y = element_text(
      size = 9,
      color = "black"
    ),
    axis.text.x = element_text(
      size = 9,
      color = "black"
    ),
    axis.title.x = element_text(
      size = 10
    ),
    plot.margin = margin(
      6, 12, 6, 6
    )
  )

# Export source data

fwrite(
  res,
  file.path(
    outdir,
    "source_data",
    "FigureS6L_anchor_enrichment_forest.tsv"
  ),
  sep = "\t"
)

ggsave(
  file.path(
    outdir,
    "FigureS6L_anchor_enrichment_forest.pdf"
  ),
  p,
  width = 5.0,
  height = 3.8,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  file.path(
    outdir,
    "FigureS6L_anchor_enrichment_forest.png"
  ),
  p,
  width = 5.0,
  height = 3.8,
  units = "in",
  dpi = 300
)

cat("\n===== FIGURE S6L FOREST DATA =====\n")
print(
  res[
    ,
    .(
      assay,
      state,
      loss_percent,
      gain_percent,
      OR,
      CI_low,
      CI_high,
      FDR
    )
  ]
)

cat("\nWrote:\n")
cat("  FigureS6L_anchor_enrichment_forest.pdf\n")
cat("  FigureS6L_anchor_enrichment_forest.png\n")
cat("  FigureS6L_anchor_enrichment_forest_source_data.tsv\n")
