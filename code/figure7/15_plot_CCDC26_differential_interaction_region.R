suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

edge_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_differential_interaction_region_membership_20kb.tsv"
)

anchor_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_differential_region_anchor_annotations.tsv"
)

domain_file <- paste0(
  "output/figure7/source_data/",
  "Figure7G_differential_regions_ranked.tsv"
)

outdir <- "output/figure7"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

domain_id_target <- 994L

edges <- fread(edge_file)
anchors <- fread(anchor_file)
domains <- fread(domain_file)

d <- domains[domain_id == domain_id_target]

if (nrow(d) != 1L) {
  stop("Expected exactly one row for domain ", domain_id_target)
}

e <- edges[domain_id == domain_id_target]
a <- anchors[domain_id == domain_id_target]

if (!nrow(e)) {
  stop("No loops found for domain ", domain_id_target)
}

if (!nrow(a)) {
  stop("No anchors found for domain ", domain_id_target)
}

e[
  ,
  `:=`(
    x1 = (start1 + end1) / 2,
    x2 = (start2 + end2) / 2
  )
]

e[
  ,
  `:=`(
    xmin = pmin(x1, x2),
    xmax = pmax(x1, x2)
  )
]

e[
  ,
  arc_height := (xmax - xmin) / 2
]

a[
  ,
  midpoint := (start + end) / 2
]

a[
  ,
  `:=`(
    H3K27ac_down = as.integer(H3K27ac_down > 0),
    H3K27ac_up = as.integer(H3K27ac_up > 0),
    IKAROS_any = as.integer(IKAROS_any > 0),
    ERG_any = as.integer(ERG_any > 0)
  )
]

annotation_long <- melt(
  a,
  id.vars = c(
    "domain_id",
    "anchor",
    "chr",
    "start",
    "end",
    "midpoint",
    "anchor_degree"
  ),
  measure.vars = c(
    "H3K27ac_down",
    "H3K27ac_up",
    "IKAROS_any",
    "ERG_any"
  ),
  variable.name = "feature",
  value.name = "overlap"
)

annotation_long[
  ,
  feature := factor(
    feature,
    levels = c(
      "H3K27ac_down",
      "H3K27ac_up",
      "IKAROS_any",
      "ERG_any"
    ),
    labels = c(
      "H3K27ac down",
      "H3K27ac up",
      "IKAROS",
      "ERG"
    )
  )
]

xmin_plot <- min(c(e$start1, e$start2, a$start))
xmax_plot <- max(c(e$end1, e$end2, a$end))

arc_data <- rbindlist(
  lapply(
    seq_len(nrow(e)),
    function(i) {
      x1 <- e$xmin[i]
      x2 <- e$xmax[i]
      center <- (x1 + x2) / 2
      radius <- (x2 - x1) / 2

      theta <- seq(pi, 0, length.out = 100)

      data.table(
        loop_id = e$loop_id[i],
        x = center + radius * cos(theta),
        y = radius * sin(theta),
        direction = e$direction[i],
        logFC = e$logFC[i],
        FDR = e$FDR[i]
      )
    }
  )
)

max_arc <- max(arc_data$y)

p_arc <- ggplot() +
  geom_path(
    data = arc_data,
    aes(
      x = x,
      y = y,
      group = loop_id,
      colour = direction
    ),
    linewidth = 0.8,
    alpha = 0.85
  ) +
  geom_segment(
    data = a,
    aes(
      x = start,
      xend = end,
      y = 0,
      yend = 0
    ),
    linewidth = 3,
    lineend = "butt",
    colour = "black"
  ) +
  scale_colour_manual(
    values = c(
      Loss = "#377EB8",
      Gain = "#E41A1C"
    ),
    drop = FALSE
  ) +
  scale_x_continuous(
    limits = c(xmin_plot, xmax_plot),
    labels = function(x) sprintf("%.2f", x / 1e6),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  scale_y_continuous(
    limits = c(0, max_arc * 1.08),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = NULL,
    y = NULL,
    colour = "Differential loop"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank(),
    legend.position = "right",
    plot.margin = margin(5.5, 5.5, 0, 5.5)
  )

p_ann <- ggplot(
  annotation_long,
  aes(
    x = midpoint,
    y = feature
  )
) +
  geom_tile(
    aes(fill = factor(overlap)),
    width = 8500,
    height = 0.72,
    colour = NA
  ) +
  scale_fill_manual(
    values = c(
      "0" = "white",
      "1" = "black"
    ),
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(xmin_plot, xmax_plot),
    breaks = pretty(c(xmin_plot, xmax_plot), n = 5),
    labels = function(x) sprintf("%.2f", x / 1e6),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(
    x = paste0(d$chr, " position (Mb)"),
    y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_line(),
    axis.text.y = element_text(colour = "black"),
    plot.margin = margin(0, 5.5, 5.5, 5.5)
  )

summary_text <- sprintf(
  paste0(
    "CCDC26 differential interaction region\n",
    "%s:%.2f-%.2f Mb   |   ",
    "%d loops: %d loss, %d gain   |   ",
    "%d unique anchors"
  ),
  d$chr,
  d$domain_start / 1e6,
  d$domain_end / 1e6,
  d$n_loops,
  d$n_loss,
  d$n_gain,
  d$n_unique_anchors
)

p <- (
  p_arc /
    p_ann +
    plot_layout(
      heights = c(3.2, 1)
    )
) +
  plot_annotation(
    title = summary_text
  ) &
  theme(
    plot.title = element_text(
      size = 13,
      face = "plain",
      hjust = 0
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7_CCDC26_differential_interaction_region.pdf"
  ),
  p,
  width = 9,
  height = 5.2,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure7_CCDC26_differential_interaction_region.png"
  ),
  p,
  width = 9,
  height = 5.2,
  dpi = 180
)

fwrite(
  e,
  file.path(
    srcdir,
    "Figure7_CCDC26_differential_interaction_region_loops.tsv"
  ),
  sep = "\t"
)

fwrite(
  a,
  file.path(
    srcdir,
    "Figure7_CCDC26_differential_interaction_region_anchors.tsv"
  ),
  sep = "\t"
)

cat("\n=== CCDC26 DIFFERENTIAL INTERACTION REGION ===\n")
cat(
  d$chr,
  ":",
  d$domain_start,
  "-",
  d$domain_end,
  "\n",
  sep = ""
)
cat("Loops:", nrow(e), "\n")
print(e[, .N, by = direction])
cat("Unique annotated anchors:", nrow(a), "\n")

cat("\nAnchor annotations:\n")
print(
  a[
    ,
    .(
      anchors = .N,
      H3K27ac_down = sum(H3K27ac_down),
      H3K27ac_up = sum(H3K27ac_up),
      IKAROS = sum(IKAROS_any),
      ERG = sum(ERG_any)
    )
  ]
)

cat("\nHighest-degree anchors:\n")
print(
  a[
    order(-anchor_degree),
    .(
      chr,
      start,
      end,
      anchor_degree,
      H3K27ac_down,
      H3K27ac_up,
      IKAROS_any,
      ERG_any
    )
  ][1:min(10L, .N)]
)

cat("\nDone.\n")
