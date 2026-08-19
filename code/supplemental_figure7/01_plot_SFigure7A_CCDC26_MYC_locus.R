suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(patchwork)
  library(rtracklayer)
  library(IKdata)
})

# ============================================================
# Figure 6H — CCDC26 differential interaction locus
# ============================================================

region_chr <- "chr8"
region_start <- 129350000L
region_end   <- 129750000L

domain_start <- 129410000L
domain_end   <- 129690000L

loop_file <- paste0(
  "output/figure6/source_data/",
  "Figure6H_CCDC26_differential_domain_loops.tsv"
)

stopifnot(file.exists(loop_file))
loops <- fread(loop_file)

# ------------------------------------------------------------
# Basic checks
# ------------------------------------------------------------

stopifnot(nrow(loops) == 16)
stopifnot(all(loops$direction == "Loss"))

message("CCDC26 differential loops: ", nrow(loops))
message("Loss: ", sum(loops$direction == "Loss"))
message("Gain: ", sum(loops$direction == "Gain"))

# ------------------------------------------------------------
# Gene annotation
# ------------------------------------------------------------

ex <- IKdata::rna.reference(feature.type = "exon")
ex <- ex[
  as.character(seqnames(ex)) == region_chr &
  end(ex) >= region_start &
  start(ex) <= region_end
]

gene_names <- unique(mcols(ex)$gene_name)
message(
  "Genes in window: ",
  paste(na.omit(gene_names), collapse = ", ")
)

# ------------------------------------------------------------
# Common x scale
# ------------------------------------------------------------

xscale <- scale_x_continuous(
  limits = c(region_start, region_end),
  expand = c(0, 0),
  breaks = seq(129350000, 129750000, by = 100000),
  labels = function(x) sprintf("%.2f", x / 1e6)
)

base_theme <- theme_classic(base_size = 10) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    plot.margin = margin(1, 8, 1, 8)
  )

# ------------------------------------------------------------
# Differential loops
# ------------------------------------------------------------

arc_dt <- copy(loops)

arc_dt[, x1 := (start1 + end1) / 2]
arc_dt[, x2 := (start2 + end2) / 2]

# Parametric semicircles
arc_points <- rbindlist(lapply(seq_len(nrow(arc_dt)), function(k) {

  a <- arc_dt$x1[k]
  b <- arc_dt$x2[k]

  theta <- seq(0, pi, length.out = 100)

  data.table(
    loop_id = arc_dt$loop_id[k],
    x = (a + b)/2 + (b - a)/2 * cos(theta),
    y = abs((b - a)/2 * sin(theta)),
    FDR = arc_dt$FDR[k],
    logFC = arc_dt$logFC[k]
  )
}))

p_loops <- ggplot(
  arc_points,
  aes(x = x, y = y, group = loop_id)
) +
  geom_line(
    colour = "#377eb8",
    linewidth = 0.55,
    alpha = 0.80
  ) +
  annotate(
    "rect",
    xmin = domain_start,
    xmax = domain_end,
    ymin = -Inf,
    ymax = Inf,
    fill = NA,
    colour = "grey60",
    linewidth = 0.35,
    linetype = 2
  ) +
  xscale +
  labs(
    title = "CCDC26 differential interaction region",
    subtitle = sprintf(
      "%s:%.2f-%.2f Mb | %d differential loops: %d loss, %d gain",
      region_chr,
      domain_start / 1e6,
      domain_end / 1e6,
      nrow(loops),
      sum(loops$direction == "Loss"),
      sum(loops$direction == "Gain")
    )
  ) +
  base_theme +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9)
  )

# ------------------------------------------------------------
# Gene track
# ------------------------------------------------------------

gene_dt <- as.data.table(as.data.frame(ex))

if ("gene_name" %in% names(gene_dt)) {

  gene_dt <- gene_dt[
    !is.na(gene_name) &
    gene_name %in% c("CCDC26", "PVT1", "MYC")
  ]

  if (nrow(gene_dt)) {

    gene_span <- gene_dt[, .(
      start = min(start),
      end = max(end)
    ), by = gene_name]

    p_gene <- ggplot(gene_span) +
      geom_segment(
        aes(x = start, xend = end, y = 0, yend = 0),
        linewidth = 1
      ) +
      geom_text(
        aes(x = (start + end)/2, y = 0.18, label = gene_name),
        size = 3.3,
        fontface = "italic"
      ) +
      xscale +
      coord_cartesian(ylim = c(-0.15, 0.45)) +
      labs(x = "chr8 position (Mb)") +
      base_theme

  } else {

    p_gene <- ggplot() +
      xscale +
      labs(x = "chr8 position (Mb)") +
      base_theme
  }

} else {

  p_gene <- ggplot() +
    xscale +
    labs(x = "chr8 position (Mb)") +
    base_theme
}

# ------------------------------------------------------------
# Temporary annotation placeholder
#
# Regulatory BED and ATAC tracks are added next using the
# already-identified repository files. This first version
# deliberately establishes the shared genomic coordinate
# system and the exact 16-loop CCDC26 domain.
# ------------------------------------------------------------

p <- p_loops / p_gene +
  plot_layout(heights = c(5, 1))

dir.create("output/figure6", recursive = TRUE, showWarnings = FALSE)

ggsave(
  "output/figure6/SFigure7A_CCDC26_MYC_locus_base.pdf",
  p,
  width = 8.2,
  height = 4.5,
  units = "in",
  useDingbats = FALSE
)

ggsave(
  "output/figure6/SFigure7A_CCDC26_MYC_locus_base.png",
  p,
  width = 8.2,
  height = 4.5,
  units = "in",
  dpi = 300
)

message("Done.")
