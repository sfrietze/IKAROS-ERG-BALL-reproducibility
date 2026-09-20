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

# Curated, one-label-per-domain annotation for the main figure.
# Ranking itself is unchanged; this only controls displayed labels.
preferred_genes <- c(
  "ETV6",
  "IL7R",
  "ITGA6",
  "CCDC26",
  "ADAM10",
  "GJB2",
  "IKZF1",
  "DUSP1",
  "HRH2",
  "ETS1"
)

pick_preferred_gene <- function(gene_string) {

  if (
    is.na(gene_string) ||
    gene_string == ""
  ) {
    return(NA_character_)
  }

  genes <- trimws(
    unlist(
      strsplit(
        gene_string,
        ",",
        fixed = TRUE
      )
    )
  )

  hit <- preferred_genes[
    preferred_genes %in% genes
  ]

  if (length(hit)) {
    return(hit[1])
  }

  NA_character_
}

x[
  rank <= 20,
  locus_label := vapply(
    genes_inside,
    pick_preferred_gene,
    character(1)
  )
]

# Explicitly retain CCDC26 even if ranking/annotation details change slightly.
x[
  grepl(
    "(^|,)CCDC26(,|$)",
    genes_inside
  ),
  locus_label := "CCDC26"
]

# Do not label lower-ranked regions in the main panel.
x[
  rank > 20,
  locus_label := NA_character_
]

fwrite(
  x,
  "output/figure7/final/source_data/Figure7B_ranked_differential_domains.tsv",
  sep = "\t"
)

p <- ggplot(
  x,
  aes(
    x = rank,
    y = n_loops,
    color = direction_class
  )
) +
  geom_point(
    data = x[
      direction_class == "Mixed"
    ],
    size = 2.2,
    alpha = 1
  ) +
  geom_point(
    data = x[
      direction_class == "Loss"
    ],
    size = 2.2,
    alpha = 1
  ) +
  geom_point(
    data = x[
      direction_class == "Gain"
    ],
    size = 2.2,
    alpha = 1
  ) +
  geom_text_repel(
    data = x[!is.na(locus_label)],
    aes(label = locus_label),
    color = "black",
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
  "output/figure7/final/Figure7B_ranked_differential_domains.pdf",
  p,
  width = 5.5,
  height = 4.2,
  device = cairo_pdf
)
