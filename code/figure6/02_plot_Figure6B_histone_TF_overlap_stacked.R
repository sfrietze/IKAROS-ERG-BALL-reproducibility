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
  "figure6"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

mark_levels <- c(
  "H3K27ac",
  "H3K27me3",
  "H3K9me3",
  "H3K4me1",
  "H3K4me3"
)

binding_levels <- c(
  "IKAROS only",
  "ERG only",
  "ERG + IKAROS",
  "Unbound"
)

# Load differential histone-mark regions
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

csaw_sig <- csaw_dt[
  FDR < 0.05 &
    mark %in% mark_levels &
    direction %in% c("up", "down")
]

if (nrow(csaw_sig) == 0) {
  stop("No significant differential histone-mark regions were found.")
}

# Load ERG peak sets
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

# Load IKAROS peaks
ikaros_gr <- readRDS(
  file.path(
    data_dir,
    "ikaros_peaks.rds"
  )
)

# Convert differential regions to GRanges
csaw_gr <- GRanges(
  seqnames = csaw_sig$seqnames,
  ranges = IRanges(
    start = csaw_sig$start,
    end = csaw_sig$end
  )
)

csaw_overlap_dt <- copy(csaw_sig)

csaw_overlap_dt[
  ,
  `:=`(
    ERG_bound = overlapsAny(
      csaw_gr,
      gr_erg_all
    ),
    IKAROS_bound = overlapsAny(
      csaw_gr,
      ikaros_gr
    )
  )
]

# Create mutually exclusive occupancy groups
csaw_overlap_dt[
  ,
  binding_group := fcase(
    ERG_bound & IKAROS_bound,
    "ERG + IKAROS",

    IKAROS_bound & !ERG_bound,
    "IKAROS only",

    ERG_bound & !IKAROS_bound,
    "ERG only",

    default = "Unbound"
  )
]

# Count regions in each mutually exclusive group
overlap_counts <- csaw_overlap_dt[
  ,
  .N,
  by = .(
    mark,
    direction,
    binding_group
  )
]

# Add zero-count combinations so every bar has all four groups
plot_grid <- CJ(
  mark = mark_levels,
  direction = c("down", "up"),
  binding_group = binding_levels,
  unique = TRUE
)

plot_dt <- merge(
  plot_grid,
  overlap_counts,
  by = c(
    "mark",
    "direction",
    "binding_group"
  ),
  all.x = TRUE
)

plot_dt[
  is.na(N),
  N := 0L
]

# Calculate total number and percentage of differential regions
plot_dt[
  ,
  total := sum(N),
  by = .(
    mark,
    direction
  )
]

plot_dt[
  ,
  percent := fifelse(
    total > 0,
    100 * N / total,
    0
  )
]

plot_dt[
  ,
  direction_label := factor(
    direction,
    levels = c("down", "up"),
    labels = c("Loss", "Gain")
  )
]

# Reverse mark levels so H3K27ac appears at the top
plot_dt[
  ,
  mark := factor(
    mark,
    levels = rev(mark_levels)
  )
]

plot_dt[
  ,
  binding_group := factor(
    binding_group,
    levels = binding_levels
  )
]

# Label colored segments that are large enough to read
plot_dt[
  ,
  segment_label := fifelse(
    binding_group != "Unbound" & percent >= 1,
    sprintf("%.1f%%", percent),
    ""
  )
]

# One total-count label per bar
total_dt <- unique(
  plot_dt[
    ,
    .(
      mark,
      direction_label,
      total
    )
  ]
)

total_dt[
  ,
  total_label := paste0("n = ", total)
]

# Save source data
write_tsv(
  as.data.frame(plot_dt),
  file.path(
    source_dir,
    "Figure6B_histone_TF_overlap_stacked.tsv"
  )
)

write_tsv(
  as.data.frame(csaw_overlap_dt),
  file.path(
    source_dir,
    "Figure6B_histone_TF_overlap_regions.tsv"
  )
)

# Make stacked bar plot
pB_stacked <- ggplot(
  plot_dt,
  aes(
    x = percent,
    y = mark,
    fill = binding_group
  )
) +
  geom_col(
    width = 0.72,
    color = "black",
    linewidth = 0.25,
    position = position_stack(
      reverse = TRUE
    )
  ) +
  geom_text(
    aes(
      label = segment_label
    ),
    position = position_stack(
      vjust = 0.5,
      reverse = TRUE
    ),
    size = 3.1,
    color = "black"
  ) +
  geom_text(
    data = total_dt,
    aes(
      x = 102,
      y = mark,
      label = total_label
    ),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.2
  ) +
  facet_wrap(
    ~direction_label,
    nrow = 1
  ) +
  scale_fill_manual(
    values = c(
      "IKAROS only" = "#67a9cf",
      "ERG only" = "#ef8a62",
      "ERG + IKAROS" = "#f6c85f",
      "Unbound" = "#d9d9d9"
    ),
    drop = FALSE
  ) +
  scale_x_continuous(
    limits = c(0, 112),
    breaks = c(
      0,
      25,
      50,
      75,
      100
    ),
    expand = expansion(
      mult = c(0, 0)
    )
  ) +
  labs(
    x = "% of differential regions",
    y = NULL,
    fill = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    axis.text = element_text(
      color = "black"
    ),
    axis.line = element_line(
      color = "black"
    ),
    axis.ticks = element_line(
      color = "black"
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    panel.spacing.x = unit(
      0.7,
      "cm"
    ),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.key.size = unit(
      0.45,
      "cm"
    ),
    plot.margin = margin(
      8,
      18,
      8,
      8
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure6B_histone_TF_overlap_stacked.pdf"
  ),
  pB_stacked,
  width = 8.0,
  height = 4.2,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure6B_histone_TF_overlap_stacked.png"
  ),
  pB_stacked,
  width = 8.0,
  height = 4.2,
  units = "in",
  dpi = 600,
  bg = "white"
)

print(
  plot_dt[
    ,
    .(
      mark,
      direction_label,
      binding_group,
      N,
      total,
      percent
    )
  ]
)

message(
  "Wrote stacked overlap plot to: ",
  file.path(
    outdir,
    "Figure6B_histone_TF_overlap_stacked.pdf"
  )
)
