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
  "figure5"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure5"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

# Load differential histone-modification regions
csaw_list <- IKdata::chipseq.load_csaw_results(
  filter_version = "raw"
)

csaw_dt <- rbindlist(
  csaw_list,
  idcol = "mark"
)

csaw_dt[
  ,
  mark := gsub(
    ".*_(H3K[^_]+|IKAROS|ERG)$",
    "\\1",
    mark
  )
]

# Retain significant differential H3K27ac regions
h3k27ac_sig <- csaw_dt[
  FDR < 0.05 &
    mark == "H3K27ac" &
    direction %in% c("up", "down")
]

if (nrow(h3k27ac_sig) == 0) {
  stop("No significant differential H3K27ac regions were found.")
}

# Load ERG and IKAROS peak sets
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

gr_erg_all <- c(
  gr_erg_con,
  gr_erg_ik1,
  gr_erg_common
)

ikaros_gr <- readRDS(
  file.path(
    data_dir,
    "ikaros_peaks.rds"
  )
)

# Convert differential H3K27ac regions to GRanges
h3k27ac_gr <- GRanges(
  seqnames = h3k27ac_sig$seqnames,
  ranges = IRanges(
    start = h3k27ac_sig$start,
    end = h3k27ac_sig$end
  )
)

h3k27ac_overlap_dt <- copy(h3k27ac_sig)

h3k27ac_overlap_dt[
  ,
  `:=`(
    ERG_bound = overlapsAny(
      h3k27ac_gr,
      gr_erg_all
    ),
    IKAROS_bound = overlapsAny(
      h3k27ac_gr,
      ikaros_gr
    )
  )
]

# Calculate overlapping counts and percentages.
# The denominator is all differential H3K27ac regions
# within each direction.
h3_summary <- h3k27ac_overlap_dt[
  ,
  .(
    total = .N,
    ERG_n = sum(ERG_bound),
    IKAROS_n = sum(IKAROS_bound),
    Both_n = sum(ERG_bound & IKAROS_bound)
  ),
  by = direction
]

h3_plot_dt <- rbindlist(
  list(
    h3_summary[
      ,
      .(
        direction,
        total,
        overlap = "ERG",
        n_overlap = ERG_n
      )
    ],
    h3_summary[
      ,
      .(
        direction,
        total,
        overlap = "IKAROS",
        n_overlap = IKAROS_n
      )
    ],
    h3_summary[
      ,
      .(
        direction,
        total,
        overlap = "ERG + IKAROS",
        n_overlap = Both_n
      )
    ]
  )
)

h3_plot_dt[
  ,
  percent := 100 * n_overlap / total
]

h3_plot_dt[
  ,
  direction := factor(
    direction,
    levels = c("down", "up"),
    labels = c("Loss", "Gain")
  )
]

h3_plot_dt[
  ,
  overlap := factor(
    overlap,
    levels = c(
      "ERG",
      "IKAROS",
      "ERG + IKAROS"
    )
  )
]

# Save source data before plotting
write_tsv(
  as.data.frame(h3_plot_dt),
  file.path(
    source_dir,
    "Figure5B_H3K27ac_TF_overlap_inset.tsv"
  )
)

write_tsv(
  as.data.frame(h3k27ac_overlap_dt),
  file.path(
    source_dir,
    "Figure5B_H3K27ac_overlap_regions.tsv"
  )
)

# Plot
pB_inset <- ggplot(
  h3_plot_dt,
  aes(
    x = overlap,
    y = percent,
    fill = direction
  )
) +
  geom_col(
    position = position_dodge(width = 0.76),
    width = 0.68,
    color = "black",
    linewidth = 0.35
  ) +
  geom_text(
    aes(
      label = sprintf("%.1f%%", percent)
    ),
    position = position_dodge(width = 0.76),
    vjust = -0.35,
    size = 3.5
  ) +
  scale_fill_manual(
    values = c(
      "Loss" = "#313695",
      "Gain" = "#d73027"
    )
  ) +
  scale_y_continuous(
    limits = c(
      0,
      max(h3_plot_dt$percent) * 1.25
    ),
    expand = expansion(
      mult = c(0, 0)
    )
  ) +
  labs(
    x = NULL,
    y = "% of differential\nH3K27ac regions",
    fill = NULL,
    title = "H3K27ac overlap"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1,
      color = "black"
    ),
    axis.text.y = element_text(
      color = "black"
    ),
    axis.line = element_line(
      color = "black"
    ),
    axis.ticks = element_line(
      color = "black"
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.position = "top"
  )

ggsave(
  file.path(
    outdir,
    "Figure5B_H3K27ac_TF_overlap_inset.pdf"
  ),
  pB_inset,
  width = 4.0,
  height = 3.4,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure5B_H3K27ac_TF_overlap_inset.png"
  ),
  pB_inset,
  width = 4.0,
  height = 3.4,
  units = "in",
  dpi = 600,
  bg = "white"
)

print(h3_plot_dt)

message(
  "Wrote H3K27ac overlap inset to: ",
  file.path(
    outdir,
    "Figure5B_H3K27ac_TF_overlap_inset.pdf"
  )
)
