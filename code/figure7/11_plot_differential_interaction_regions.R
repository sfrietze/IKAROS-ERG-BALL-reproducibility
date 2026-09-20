suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

infile <- "output/figure7/source_data/Figure7G_differential_regions_ranked.tsv"
outfile <- "output/figure7/Figure7G_differential_interaction_regions.pdf"

x <- fread(infile)

stopifnot(
  all(c(
    "rank",
    "chr",
    "domain_start",
    "domain_end",
    "n_loops",
    "direction_class",
    "max_anchor_degree",
    "DEG_genes_inside"
  ) %in% names(x))
)

plot_n <- 100L
pdat <- copy(x[rank <= plot_n])

pdat[, plot_label := NA_character_]

label_genes <- c(
  "ETV6",
  "IL7R",
  "ITGA6",
  "CCDC26",
  "GJB2",
  "IKZF1",
  "HRH2",
  "MRC1",
  "ETS1",
  "CORO2A",
  "CD44"
)

for (g in label_genes) {
  ii <- which(
    !is.na(pdat$genes_inside) &
      grepl(
        paste0("(^|,)", g, "(,|$)"),
        pdat$genes_inside
      )
  )

  if (length(ii) > 0L) {
    pdat[ii[1], plot_label := g]
  }
}

pdat[
  rank == 1L,
  plot_label := "ETV6"
]

p <- ggplot(
  pdat,
  aes(
    x = rank,
    y = n_loops
  )
) +
  geom_point(
    aes(fill = direction_class),
    shape = 21,
    size = 3.8,
    stroke = 0.7,
    color = "grey35",
    alpha = 0.85
  ) +
  geom_text_repel(
    data = pdat[
      !is.na(plot_label) &
      plot_label != ""
    ],
    aes(label = plot_label),
    color = "black",
    size = 3.0,
    box.padding = 0.5,
    point.padding = 0.35,
    min.segment.length = 0,
    segment.color = "grey40",
    segment.size = 0.3,
    max.overlaps = Inf,
    force = 1.5,
    force_pull = 0.5,
    direction = "both",
    seed = 1,
    show.legend = FALSE
  ) +
  scale_fill_manual(
    values = c(
      Loss = "#377EB8",
      Mixed = "gray60",
      Gain = "#E41A1C"
    ),
    breaks = c(
      "Loss",
      "Mixed",
      "Gain"
    )
  ) +
  scale_x_continuous(
    breaks = c(
      1,
      25,
      50,
      75,
      100
    ),
    expand = expansion(
      mult = c(
        0.02,
        0.05
      )
    )
  ) +
  labs(
    x = "Differential interaction region rank",
    y = "Significant loops",
    fill = NULL
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    legend.position = "right",
    axis.text = element_text(
      color = "black"
    ),
    axis.title = element_text(
      color = "black"
    ),
    legend.key = element_blank()
  )

ggsave(
  outfile,
  p,
  width = 5.2,
  height = 4.2,
  device = cairo_pdf
)

cat("Input:", infile, "\n")
cat("Domains plotted:", nrow(pdat), "\n")
cat("Output:", outfile, "\n")
