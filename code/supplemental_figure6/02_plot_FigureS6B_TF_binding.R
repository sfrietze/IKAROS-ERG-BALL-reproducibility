#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(readr)
})

project_dir <- normalizePath(".", mustWork = TRUE)

data_dir <- file.path(
  project_dir,
  "data",
  "figure6"
)

outdir <- file.path(
  project_dir,
  "output",
  "supplemental_figure6_histone"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

selected_marks <- c(
  "H3K27ac",
  "H3K27me3",
  "H3K36me3",
  "H3K4me1",
  "H3K4me3",
  "H3K9me3"
)

csaw_list <- IKdata::chipseq.load_csaw_results(
  filter_version = "raw"
)

csaw_dt <- rbindlist(
  csaw_list,
  idcol = "source"
)

csaw_dt[
  ,
  mark := gsub(
    ".*_(H3K[^_]+|IKAROS|ERG)$",
    "\\1",
    source
  )
]

csaw_sig <- csaw_dt[
  FDR < 0.05 &
    mark %in% selected_marks &
    direction %in% c("up", "down")
]

gr_erg_con <- readRDS(
  file.path(
    data_dir,
    "gr_erg_con.rds"
  )
)

gr_erg_ik1 <- readRDS(
  file.path(
    data_dir,
    "gr_erg_ik1.rds"
  )
)

gr_erg_common <- readRDS(
  file.path(
    data_dir,
    "gr_erg_common.rds"
  )
)

ikaros_gr <- readRDS(
  file.path(
    data_dir,
    "ikaros_peaks.rds"
  )
)

csaw_gr <- GRanges(
  seqnames = csaw_sig$seqnames,
  ranges = IRanges(
    start = csaw_sig$start,
    end = csaw_sig$end
  )
)

has_erg_con <- countOverlaps(
  csaw_gr,
  gr_erg_con
) > 0

has_erg_ik1 <- countOverlaps(
  csaw_gr,
  gr_erg_ik1
) > 0

has_erg_common <- countOverlaps(
  csaw_gr,
  gr_erg_common
) > 0

has_erg <- (
  has_erg_con |
    has_erg_ik1 |
    has_erg_common
)

has_ikaros <- countOverlaps(
  csaw_gr,
  ikaros_gr
) > 0

csaw_sig[
  ,
  has_ERG := has_erg
]

csaw_sig[
  ,
  has_IKAROS := has_ikaros
]

binding_summary <- csaw_sig[
  ,
  .(
    total = .N,
    ERG = sum(has_ERG),
    IKAROS = sum(has_IKAROS),
    ERG_IKAROS = sum(
      has_ERG &
        has_IKAROS
    )
  ),
  by = .(
    mark,
    direction
  )
]

binding_long <- melt(
  binding_summary,
  id.vars = c(
    "mark",
    "direction",
    "total"
  ),
  measure.vars = c(
    "ERG",
    "IKAROS",
    "ERG_IKAROS"
  ),
  variable.name = "binding",
  value.name = "count"
)

binding_long[
  ,
  percent := 100 * count / total
]

binding_long[
  ,
  binding := factor(
    binding,
    levels = c(
      "ERG",
      "IKAROS",
      "ERG_IKAROS"
    ),
    labels = c(
      "ERG",
      "IKAROS",
      "ERG + IKAROS"
    )
  )
]

binding_long[
  ,
  direction := factor(
    direction,
    levels = c(
      "down",
      "up"
    )
  )
]

binding_long[
  ,
  mark := factor(
    mark,
    levels = selected_marks
  )
]

p <- ggplot(
  binding_long,
  aes(
    x = direction,
    y = mark,
    fill = percent
  )
) +
  geom_tile(
    color = "white"
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.0f%%",
        percent
      )
    ),
    size = 3
  ) +
  facet_wrap(
    ~binding,
    nrow = 1
  ) +
  scale_fill_gradient(
    low = "white",
    high = "darkblue"
  ) +
  theme_classic(
    base_size = 10
  ) +
  labs(
    x = "Direction",
    y = "Histone mark",
    fill = "% with binding"
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 9),
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5
    )
  )

ggsave(
  file.path(
    outdir,
    "FigureS6B_TF_binding.pdf"
  ),
  p,
  width = 5,
  height = 3.7,
  device = cairo_pdf
)

write_tsv(
  as.data.frame(binding_long),
  file.path(
    source_dir,
    "FigureS6B_TF_binding_percentages.tsv"
  )
)

write_tsv(
  as.data.frame(binding_summary),
  file.path(
    source_dir,
    "FigureS6B_TF_binding_counts.tsv"
  )
)

message(
  "Figure written to: ",
  file.path(
    outdir,
    "FigureS6B_TF_binding.pdf"
  )
)
