#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/figure7/final/source_data/Figure7B_ERG_CRISPRi_MFI_samples.tsv"
outdir <- "output/figure7/rebuttal"
srcdir <- file.path(outdir, "source_data")

dat <- fread(infile)

keep <- c("NT-1", "ERG-g3", "ERG-g4", "ERG-g5", "ERG-g6")

d <- dat[
  cell_line == "PDX2" &
    as.character(guide) %in% keep
]

d[
  ,
  guide := factor(
    as.character(guide),
    levels = keep
  )
]

d[
  ,
  site := factor(
    fifelse(
      guide == "NT-1",
      "Non-targeting",
      fifelse(
        guide %in% c("ERG-g3", "ERG-g4", "ERG-g5"),
        "Intron 3",
        "Intron 1"
      )
    ),
    levels = c("Non-targeting", "Intron 3", "Intron 1")
  )
]

sum_dt <- d[
  ,
  .(
    n = .N,
    mean = mean(value),
    sd = sd(value),
    sem = sd(value) / sqrt(.N)
  ),
  by = .(guide, site)
]

ctrl <- d[guide == "NT-1", value]

stats <- rbindlist(
  lapply(
    keep[-1],
    function(g) {
      x <- d[guide == g, value]
      tt <- t.test(
        x,
        ctrl,
        alternative = "two.sided",
        var.equal = FALSE
      )

      data.table(
        guide = g,
        n_NT1 = length(ctrl),
        n_guide = length(x),
        mean_NT1 = mean(ctrl),
        mean_guide = mean(x),
        difference = mean(x) - mean(ctrl),
        t = unname(tt$statistic),
        df = unname(tt$parameter),
        p_value = tt$p.value
      )
    }
  )
)

stats[
  ,
  p_adj_holm := p.adjust(
    p_value,
    method = "holm"
  )
]

stats[
  ,
  label := fifelse(
    p_adj_holm < 0.001, "***",
    fifelse(
      p_adj_holm < 0.01, "**",
      fifelse(
        p_adj_holm < 0.05, "*", "ns"
      )
    )
  )
]

stats[
  ,
  guide := factor(
    guide,
    levels = keep
  )
]

stats[
  ,
  x1 := 1
]

stats[
  ,
  x2 := match(
    as.character(guide),
    keep
  )
]

stats[
  ,
  y := c(123, 133, 143, 153)
]

cols <- c(
  "NT-1" = "#000000",
  "ERG-g3" = "#C7C6E2",
  "ERG-g4" = "#B1AED4",
  "ERG-g5" = "#9995C8",
  "ERG-g6" = "#79A7A3"
)

xlabels <- c(
  "NT-1" = "NT-1",
  "ERG-g3" = "ERG-g3\nintron 3",
  "ERG-g4" = "ERG-g4\nintron 3",
  "ERG-g5" = "ERG-g5\nintron 3",
  "ERG-g6" = "ERG-g6\nintron 1"
)

p <- ggplot(
  sum_dt,
  aes(
    x = guide,
    y = mean,
    fill = guide
  )
) +
  geom_col(
    width = 0.72
  ) +
  geom_errorbar(
    aes(
      ymin = pmax(0, mean - sem),
      ymax = mean + sem
    ),
    width = 0.16,
    linewidth = 0.6
  ) +
  geom_point(
    data = d,
    aes(
      x = guide,
      y = value
    ),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0.07,
      seed = 1
    ),
    shape = 21,
    size = 2.3,
    stroke = 0.8,
    fill = "white"
  ) +
  geom_segment(
    data = stats,
    aes(
      x = x1,
      xend = x2,
      y = y,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +
  geom_segment(
    data = stats,
    aes(
      x = x1,
      xend = x1,
      y = y - 2,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +
  geom_segment(
    data = stats,
    aes(
      x = x2,
      xend = x2,
      y = y - 2,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.45
  ) +
  geom_text(
    data = stats,
    aes(
      x = (x1 + x2) / 2,
      y = y + 2.5,
      label = label
    ),
    inherit.aes = FALSE,
    size = 4
  ) +
  scale_fill_manual(
    values = cols,
    guide = "none"
  ) +
  scale_x_discrete(
    labels = xlabels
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
    axis.text = element_text(
      color = "black"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

fwrite(
  d,
  file.path(
    srcdir,
    "ERG_CRISPRi_intron_specificity_samples.tsv"
  ),
  sep = "\t"
)

fwrite(
  sum_dt,
  file.path(
    srcdir,
    "ERG_CRISPRi_intron_specificity_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  stats,
  file.path(
    srcdir,
    "ERG_CRISPRi_intron_specificity_statistics.tsv"
  ),
  sep = "\t"
)

ggsave(
  file.path(
    outdir,
    "ERG_CRISPRi_intron_specificity.pdf"
  ),
  p,
  width = 4.3,
  height = 4.4,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "ERG_CRISPRi_intron_specificity.png"
  ),
  p,
  width = 4.3,
  height = 4.4,
  dpi = 400
)

print(sum_dt)
print(stats)
