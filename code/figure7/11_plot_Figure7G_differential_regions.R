suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

x <- fread(
  "output/figure7/source_data/Figure7_differential_interaction_regions_final.tsv"
)

setorder(
  x,
  -n_loops,
  -max_anchor_degree,
  min_FDR
)

x[, rank := seq_len(.N)]

x[, locus_label := NA_character_]

x[
  chr == "chr8" &
  domain_start == 129410000 &
  domain_end == 129690000,
  locus_label := "CCDC26"
]

top_label <- x[
  rank <= 20 &
  !is.na(DEG_genes_inside) &
  DEG_genes_inside != "",
  .I
]

x[
  top_label,
  locus_label := fifelse(
    is.na(locus_label),
    sub(",.*", "", DEG_genes_inside),
    locus_label
  )
]

x[
  rank > 12 &
  locus_label != "CCDC26",
  locus_label := NA_character_
]

x[
  ,
  direction_class := factor(
    direction_class,
    levels = c("Loss", "Mixed", "Gain")
  )
]

fwrite(
  x,
  "output/figure7/source_data/Figure7G_differential_regions_ranked.tsv",
  sep = "\t"
)

p <- ggplot(
  x,
  aes(
    x = rank,
    y = n_loops,
    color = direction_class,
    size = max_anchor_degree
  )
) +
  geom_point(
    alpha = 0.75
  ) +
  geom_text_repel(
    data = x[!is.na(locus_label)],
    aes(label = locus_label),
    size = 3,
    box.padding = 0.3,
    point.padding = 0.2,
    max.overlaps = Inf,
    min.segment.length = 0
  ) +
  scale_color_manual(
    values = c(
      Loss = "#377EB8",
      Mixed = "gray55",
      Gain = "#E41A1C"
    )
  ) +
  scale_size_continuous(
    range = c(1.5, 5)
  ) +
  labs(
    x = "Differential interaction region rank",
    y = "Significant loops",
    color = NULL,
    size = "Maximum\nanchor degree"
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    legend.position = "right",
    axis.text = element_text(
      color = "black"
    )
  )

ggsave(
  "output/figure7/Figure7G_differential_interaction_regions.pdf",
  p,
  width = 5.5,
  height = 4.2,
  device = cairo_pdf
)
