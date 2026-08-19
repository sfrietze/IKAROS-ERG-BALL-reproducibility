#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- paste0(
  "output/supplemental_figure6/final/source_data/",
  "SFigure6E_RNA_HiChIP_EPL_source_data.tsv"
)

outdir <- "output/supplemental_figure6/final"
source_dir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(infile))

x <- fread(infile)

required <- c(
  "gene",
  "mean_CON",
  "mean_IK1",
  "log10_CON",
  "log10_IK1",
  "EPL_CON",
  "EPL_IK1"
)

if (!all(required %in% names(x))) {
  stop(
    "Missing columns: ",
    paste(setdiff(required, names(x)), collapse = ", ")
  )
}

con <- x[
  mean_CON > 0 &
    is.finite(log10_CON) &
    is.finite(EPL_CON),
  .(
    gene,
    RNA = log10_CON,
    EPL = EPL_CON
  )
]

ik1 <- x[
  mean_IK1 > 0 &
    is.finite(log10_IK1) &
    is.finite(EPL_IK1),
  .(
    gene,
    RNA = log10_IK1,
    EPL = EPL_IK1
  )
]

assign_decile <- function(z) {
  r <- frank(
    z,
    ties.method = "average",
    na.last = "keep"
  )

  pmin(
    10L,
    pmax(
      1L,
      ceiling(10 * r / max(r, na.rm = TRUE))
    )
  )
}

con[
  ,
  RNA_quantile := assign_decile(RNA)
]

ik1[
  ,
  RNA_quantile := assign_decile(RNA)
]

quantiles_show <- c(
  1L,
  2L,
  5L,
  6L,
  9L,
  10L
)

con <- con[
  RNA_quantile %in% quantiles_show
]

ik1 <- ik1[
  RNA_quantile %in% quantiles_show
]

con[
  ,
  condition := "Control"
]

ik1[
  ,
  condition := "IK1"
]

plot_dt <- rbindlist(
  list(
    con,
    ik1
  ),
  use.names = TRUE
)

plot_dt[
  ,
  RNA_quantile := factor(
    RNA_quantile,
    levels = quantiles_show
  )
]

plot_dt[
  ,
  condition := factor(
    condition,
    levels = c(
      "Control",
      "IK1"
    )
  )
]

stats_dt <- plot_dt[
  ,
  {
    kt <- kruskal.test(
      EPL ~ RNA_quantile
    )

    .(
      n = .N,
      statistic = unname(kt$statistic),
      df = unname(kt$parameter),
      pvalue = kt$p.value
    )
  },
  by = condition
]

stats_dt[
  ,
  p_label := fifelse(
    pvalue < 0.001,
    "p < 0.001",
    paste0(
      "p = ",
      format.pval(
        pvalue,
        digits = 2,
        eps = 0.001
      )
    )
  )
]

q_colors <- c(
  "1" = "#000000",
  "2" = "#54278f",
  "5" = "#fef0d9",
  "6" = "#fdcc8a",
  "9" = "#e6550d",
  "10" = "#a63603"
)

ann <- stats_dt[
  ,
  .(
    condition,
    p_label,
    x = -Inf,
    y = Inf
  )
]

p <- ggplot(
  plot_dt,
  aes(
    x = EPL,
    color = RNA_quantile
  )
) +
  geom_density(
    linewidth = 0.8,
    adjust = 1.1
  ) +
  facet_wrap(
    ~condition,
    nrow = 1
  ) +
  scale_color_manual(
    values = q_colors,
    name = "RNA quantile"
  ) +
  geom_text(
    data = ann,
    aes(
      x = x,
      y = y,
      label = p_label
    ),
    inherit.aes = FALSE,
    hjust = -0.8,
    vjust = 1.4,
    size = 3.5
  ) +
  labs(
    x = "H3K27ac EPL intensity (log10)",
    y = "Density"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    strip.background = element_rect(
      fill = "white",
      color = "black",
      linewidth = 0.7
    ),
    strip.text = element_text(
      size = 11
    ),
    legend.position = "right"
  )

ggsave(
  file.path(
    outdir,
    "SFigure6F_RNA_quantile_EPL.pdf"
  ),
  p,
  width = 7.2,
  height = 4.0,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "SFigure6F_RNA_quantile_EPL.png"
  ),
  p,
  width = 7.2,
  height = 4.0,
  dpi = 300,
  bg = "white"
)

fwrite(
  plot_dt,
  file.path(
    source_dir,
    "SFigure6F_RNA_quantile_EPL_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  stats_dt,
  file.path(
    source_dir,
    "SFigure6F_RNA_quantile_EPL_statistics.tsv"
  ),
  sep = "\t"
)

cat("\nGenes by condition and RNA quantile:\n")
print(
  plot_dt[
    ,
    .N,
    by = .(
      condition,
      RNA_quantile
    )
  ]
)

cat("\nKruskal-Wallis tests:\n")
print(stats_dt)

cat(
  "\nFigure:\n",
  file.path(
    outdir,
    "SFigure6F_RNA_quantile_EPL.pdf"
  ),
  "\n",
  sep = ""
)
