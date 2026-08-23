#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "data/figure7/ERG_CRISPRi_validation/ERG_ICF_MFI_final_clean.csv"
outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

lines <- readLines(infile, warn = FALSE)

fields <- strsplit(lines, ",", fixed = TRUE)
ncol_max <- max(lengths(fields))

mat <- t(
  vapply(
    fields,
    function(x) {
      length(x) <- ncol_max
      x[is.na(x)] <- ""
      x
    },
    character(ncol_max)
  )
)

raw <- as.data.table(mat)

header_rows <- which(
  grepl("^NT-[0-9]+$", raw[[1]])
)

cat("Guide-header rows:", paste(header_rows, collapse = ", "), "\n")

if (length(header_rows) != 2L) {
  cat("\nFirst column values:\n")
  print(raw[[1]])
  stop(
    "Expected exactly two guide-header rows; found ",
    length(header_rows),
    "."
  )
}

parse_block <- function(start, end) {

  hdr <- unlist(raw[start], use.names = FALSE)
  hdr <- as.character(hdr)

  cell_line <- tail(hdr[!is.na(hdr) & hdr != ""], 1)

  guide_cols <- which(
    grepl("^(NT|ERG)-", hdr)
  )

  guides <- hdr[guide_cols]

  rows <- raw[(start + 1):end]

  out <- rbindlist(
    lapply(seq_along(guide_cols), function(i) {

      col_i <- guide_cols[i]
      vals <- suppressWarnings(
        as.numeric(rows[[col_i]])
      )

      data.table(
        cell_line = cell_line,
        guide = guides[i],
        value = vals
      )[is.finite(value)]
    }),
    use.names = TRUE
  )

  out
}

end1 <- header_rows[2] - 1
end2 <- nrow(raw)

dat <- rbindlist(list(
  parse_block(header_rows[1], end1),
  parse_block(header_rows[2], end2)
))

dat[
  ,
  guide_class := fifelse(
    grepl("^NT-", guide),
    "NT",
    "ERG CRISPRi"
  )
]

dat[
  ,
  guide_number := as.integer(
    sub(".*-g?", "", guide)
  )
]

dat[
  ,
  guide := factor(
    guide,
    levels = c(
      "NT-1", "NT-2", "NT-3",
      "ERG-g1", "ERG-g2", "ERG-g3",
      "ERG-g4", "ERG-g5", "ERG-g6"
    )
  )
]

summary_dt <- dat[
  ,
  .(
    n = .N,
    mean = mean(value),
    sd = sd(value),
    sem = sd(value) / sqrt(.N)
  ),
  by = .(cell_line, guide, guide_class)
]

fwrite(
  dat,
  file.path(
    srcdir,
    "Figure7B_ERG_CRISPRi_MFI_samples.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    srcdir,
    "Figure7B_ERG_CRISPRi_MFI_summary.tsv"
  ),
  sep = "\t"
)


## ------------------------------------------------------------------
## Publication Figure 7B
## ------------------------------------------------------------------

plot_guides <- c(
  "NT-1", "NT-2",
  "ERG-g1", "ERG-g2", "ERG-g3", "ERG-g5"
)

plot_dt <- dat[
  as.character(guide) %in% plot_guides
]

plot_dt[
  ,
  guide := factor(
    as.character(guide),
    levels = plot_guides
  )
]

plot_dt[
  ,
  cell_line := factor(
    cell_line,
    levels = c("PDX2", "TOM1")
  )
]

cols <- c(
  "NT-1"   = "#000000",
  "NT-2"   = "#6B6B6B",
  "ERG-g1" = "#FDBB84",
  "ERG-g2" = "#FC8D3C",
  "ERG-g3" = "#C7C6E2",
  "ERG-g5" = "#9995C8"
)

sum_plot <- plot_dt[
  ,
  .(
    n = .N,
    mean = mean(value),
    sem = sd(value) / sqrt(.N)
  ),
  by = .(cell_line, guide)
]

## Export exactly the observations used in the manuscript panel
fwrite(
  plot_dt,
  file.path(
    srcdir,
    "Figure7B_ERG_CRISPRi_MFI_plotted_samples.tsv"
  ),
  sep = "\t"
)

fwrite(
  sum_plot,
  file.path(
    srcdir,
    "Figure7B_ERG_CRISPRi_MFI_plotted_summary.tsv"
  ),
  sep = "\t"
)


erg_guides <- c("ERG-g1", "ERG-g2", "ERG-g3", "ERG-g5")

stats_list <- list()

for (cl in c("PDX2", "TOM1")) {
  ctrl <- plot_dt[
    cell_line == cl & guide == "NT-1",
    value
  ]

  for (g in erg_guides) {
    test_vals <- plot_dt[
      cell_line == cl & guide == g,
      value
    ]

    tt <- t.test(
      test_vals,
      ctrl,
      alternative = "two.sided",
      var.equal = FALSE
    )

    stats_list[[length(stats_list) + 1L]] <- data.table(
      cell_line = cl,
      comparison = paste(g, "vs NT-1"),
      guide = g,
      n_NT1 = length(ctrl),
      n_guide = length(test_vals),
      mean_NT1 = mean(ctrl),
      mean_guide = mean(test_vals),
      difference = mean(test_vals) - mean(ctrl),
      t = unname(tt$statistic),
      df = unname(tt$parameter),
      p_value = tt$p.value
    )
  }
}

stats_dt <- rbindlist(stats_list)

stats_dt[
  ,
  p_adj_holm := p.adjust(p_value, method = "holm"),
  by = cell_line
]

stats_dt[
  ,
  significance_raw := fifelse(
    p_value < 0.001, "***",
    fifelse(
      p_value < 0.01, "**",
      fifelse(p_value < 0.05, "*", "ns")
    )
  )
]

stats_dt[
  ,
  significance_holm := fifelse(
    p_adj_holm < 0.001, "***",
    fifelse(
      p_adj_holm < 0.01, "**",
      fifelse(p_adj_holm < 0.05, "*", "ns")
    )
  )
]

stats_dt[
  ,
  guide := factor(
    guide,
    levels = erg_guides
  )
]

setorder(
  stats_dt,
  cell_line,
  guide
)

fwrite(
  stats_dt,
  file.path(
    srcdir,
    "Figure7B_ERG_CRISPRi_MFI_statistics.tsv"
  ),
  sep = "\t"
)

print(stats_dt)


stats_plot <- copy(stats_dt)

stats_plot[
  ,
  x1 := 1
]

stats_plot[
  ,
  x2 := match(as.character(guide), plot_guides)
]

stats_plot[
  ,
  y := fifelse(
    cell_line == "PDX2",
    c(123, 133, 143, 153),
    c(123, 133, 143, 153)
  )
]

stats_plot[
  ,
  label := significance_holm
]

p <- ggplot(
  sum_plot,
  aes(
    x = guide,
    y = mean,
    fill = guide
  )
) +
  geom_col(
    width = 0.72,
    color = NA
  ) +
  geom_errorbar(
    aes(
      ymin = pmax(0, mean - sem),
      ymax = mean + sem
    ),
    width = 0.16,
    linewidth = 0.65,
    color = "black"
  ) +
  geom_point(
    data = plot_dt,
    aes(
      x = guide,
      y = value
    ),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0.075,
      height = 0,
      seed = 1
    ),
    shape = 21,
    size = 2.25,
    stroke = 0.8,
    fill = "white",
    color = "black"
  ) +
  geom_segment(
    data = stats_plot,
    aes(
      x = x1,
      xend = x2,
      y = y,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.45,
    color = "black"
  ) +
  geom_segment(
    data = stats_plot,
    aes(
      x = x1,
      xend = x1,
      y = y - 2,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.45,
    color = "black"
  ) +
  geom_segment(
    data = stats_plot,
    aes(
      x = x2,
      xend = x2,
      y = y - 2,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.45,
    color = "black"
  ) +
  geom_text(
    data = stats_plot,
    aes(
      x = (x1 + x2) / 2,
      y = y + 2.5,
      label = label
    ),
    inherit.aes = FALSE,
    size = 4
  ) +
  facet_wrap(
    ~ cell_line,
    ncol = 1
  ) +
  scale_fill_manual(
    values = cols,
    guide = "none"
  ) +
  scale_y_continuous(
    limits = c(0, 165),
    breaks = c(0, 50, 100, 150),
    expand = expansion(
      mult = c(0, 0.02)
    )
  ) +
  labs(
    x = NULL,
    y = "ERG MFI (% of mCh-neg control)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.line = element_line(
      color = "black",
      linewidth = 0.65
    ),
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.55
    ),
    axis.text = element_text(
      color = "black"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    axis.title.y = element_text(
      margin = margin(r = 8)
    ),
    strip.background = element_rect(
      fill = "white",
      color = "black",
      linewidth = 0.65
    ),
    strip.text = element_text(
      face = "plain",
      size = 11,
      margin = margin(
        t = 2,
        r = 2,
        b = 2,
        l = 2
      )
    ),
    panel.spacing.y = grid::unit(
      0.55,
      "lines"
    ),
    plot.margin = margin(
      6, 6, 6, 6
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7B_ERG_CRISPRi_MFI.pdf"
  ),
  p,
  width = 3.25,
  height = 6.4,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7B_ERG_CRISPRi_MFI.png"
  ),
  p,
  width = 3.25,
  height = 6.4,
  dpi = 400
)

cat("\n===== FIGURE 7B DATA =====\n")
print(sum_plot)

cat("\nGuides plotted:",
    paste(plot_guides, collapse = ", "),
    "\n")

cat(
  "Written:\n ",
  file.path(
    outdir,
    "Figure7B_ERG_CRISPRi_MFI.pdf"
  ),
  "\n"
)
