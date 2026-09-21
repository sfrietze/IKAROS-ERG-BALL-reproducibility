#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomicFeatures)
  library(ChIPseeker)
  library(ggplot2)
})

region_files <- c(
  C1 = "data/figure4_chromatin/regions/C1_IKAROS_CON_specific.bed",
  C2 = "data/figure4_chromatin/regions/C2_IKAROS_IK1_specific.bed",
  C3 = "data/figure4_chromatin/regions/C3_IKAROS_shared.bed",
  C4 = "data/figure4_chromatin/regions/C4_ERG_CON_specific.bed",
  C5 = "data/figure4_chromatin/regions/C5_ERG_IK1_specific.bed",
  C6 = "data/figure4_chromatin/regions/C6_ERG_shared.bed"
)

txdb_file <- "output/figure4_chromatin/derived/gencode.v36.txdb.sqlite"

labels <- c(
  C1 = "IKAROS CON (C1)",
  C2 = "IKAROS IK1 (C2)",
  C3 = "IKAROS shared (C3)",
  C4 = "ERG CON (C4)",
  C5 = "ERG IK1 (C5)",
  C6 = "ERG shared (C6)"
)

stopifnot(
  all(file.exists(region_files)),
  file.exists(txdb_file)
)

read_bed <- function(path) {
  x <- fread(
    path,
    header = FALSE,
    select = 1:3,
    col.names = c("chr", "start", "end")
  )

  GRanges(
    seqnames = x$chr,
    ranges = IRanges(
      start = x$start + 1L,
      end = x$end
    )
  )
}

txdb <- loadDb(txdb_file)

classify_annotation <- function(x) {
  x <- as.character(x)

  fifelse(
    grepl("^Promoter", x),
    "Promoter",
    fifelse(
      grepl("Exon|Intron|UTR", x, ignore.case = TRUE),
      "Intragenic",
      "Distal Intergenic"
    )
  )
}

cat("Figure 4C peak counts:\n")
print(vapply(region_files, function(x) nrow(fread(x)), integer(1)))

annotation_dt <- rbindlist(
  lapply(names(region_files), function(cl) {
    gr <- read_bed(region_files[[cl]])

    anno <- annotatePeak(
      gr,
      TxDb = txdb,
      tssRegion = c(-3000, 3000),
      annoDb = NULL,
      verbose = FALSE
    )

    x <- as.data.table(as.data.frame(anno))

    data.table(
      Cluster = cl,
      Category = classify_annotation(x$annotation)
    )
  })
)

summary_dt <- annotation_dt[
  ,
  .N,
  by = .(Cluster, Category)
]

summary_dt[
  ,
  Percent := 100 * N / sum(N),
  by = Cluster
]

summary_dt[, Cluster := factor(
  Cluster,
  levels = names(region_files)
)]

summary_dt[, Category := factor(
  Category,
  levels = c(
    "Distal Intergenic",
    "Intragenic",
    "Promoter"
  )
)]

summary_dt[, Label := factor(
  labels[as.character(Cluster)],
  levels = rev(unname(labels))
)]

colors <- c(
  "Promoter" = "#D9D9D9",
  "Intragenic" = "#969696",
  "Distal Intergenic" = "#37474F"
)

p <- ggplot(
  summary_dt,
  aes(
    x = Percent,
    y = Label,
    fill = Category
  )
) +
  geom_col(
    width = 0.80,
    color = "black",
    linewidth = 0.8
  ) +
  geom_text(
    aes(
      label = sprintf("%.1f", Percent),
      color = Category
    ),
    position = position_stack(vjust = 0.5),
    size = 4
  ) +
  scale_fill_manual(
    values = colors,
    breaks = c(
      "Promoter",
      "Intragenic",
      "Distal Intergenic"
    ),
    name = NULL
  ) +
  scale_color_manual(
    values = c(
      "Promoter" = "#333333",
      "Intragenic" = "white",
      "Distal Intergenic" = "white"
    ),
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100),
    expand = c(0, 0)
  ) +
  labs(
    x = "Percent of Peaks",
    y = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text = element_text(color = "black"),
    axis.title.x = element_text(
      face = "bold",
      size = 14
    ),
    legend.position = "top",
    legend.direction = "horizontal"
  )

dir.create(
  "output/figure4_chromatin/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "output/figure4_chromatin/source_data",
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  summary_dt[
    order(Cluster, Category),
    .(
      Cluster = as.character(Cluster),
      Label = as.character(Label),
      Category = as.character(Category),
      Count = N,
      Percent
    )
  ],
  "output/figure4_chromatin/source_data/Figure4C_peak_annotation_summary.tsv",
  sep = "\t"
)

ggsave(
  "output/figure4_chromatin/figures/Figure4C_peak_annotation.pdf",
  p,
  width = 6.4,
  height = 5.0
)

ggsave(
  "output/figure4_chromatin/figures/Figure4C_peak_annotation.png",
  p,
  width = 6.4,
  height = 5.0,
  dpi = 300,
  bg = "white"
)

print(
  summary_dt[
    order(Cluster, Category),
    .(
      Cluster,
      Category,
      Count = N,
      Percent
    )
  ]
)
