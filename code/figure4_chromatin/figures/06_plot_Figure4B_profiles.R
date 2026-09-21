suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/figure4_chromatin/signal/Figure4B_profile_values.tsv"
outdir <- "output/figure4_chromatin/figures"
source_dir <- "output/figure4_chromatin/source_data"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

x <- fread(
  infile,
  header = FALSE,
  fill = TRUE,
  na.strings = c("", "nan", "NaN", "NA")
)

x <- x[-c(1, 2)]

stopifnot(nrow(x) == 36L)

profiles <- rbindlist(
  lapply(seq_len(nrow(x)), function(i) {
    sample <- as.character(x[[1]][i])
    group <- as.character(x[[2]][i])

    vals <- suppressWarnings(
      as.numeric(
        unlist(
          x[i, 3:ncol(x)],
          use.names = FALSE
        )
      )
    )

    vals <- vals[!is.na(vals)]

    if (length(vals) != 100L) {
      stop(
        sample,
        " / ",
        group,
        ": expected 100 bins, found ",
        length(vals)
      )
    }

    data.table(
      sample = sample,
      group = group,
      bin = seq_len(100),
      position_kb = seq(
        -2.475,
        2.475,
        by = 0.05
      ),
      signal = vals
    )
  })
)

profiles[
  ,
  `:=`(
    assay = fifelse(
      grepl("^IKAROS", sample),
      "IKAROS",
      fifelse(
        grepl("^ERG", sample),
        "ERG",
        "ATAC-seq"
      )
    ),
    condition = fifelse(
      grepl("Control$", sample),
      "CON",
      "IK1"
    )
  )
]

profiles[
  ,
  group := factor(
    group,
    levels = paste0("C", 1:6)
  )
]

profiles[
  ,
  assay := factor(
    assay,
    levels = c(
      "IKAROS",
      "ERG",
      "ATAC-seq"
    )
  )
]

profiles[
  ,
  condition := factor(
    condition,
    levels = c("CON", "IK1")
  )
]

stopifnot(
  !anyNA(profiles$group),
  uniqueN(profiles$group) == 6L,
  uniqueN(profiles$sample) == 6L
)

fwrite(
  profiles,
  file.path(
    source_dir,
    "Figure4B_signal_profiles_source_data.tsv"
  ),
  sep = "\t"
)

colors <- c(
  "IKAROS.CON" = "#92C5DE",
  "IKAROS.IK1" = "#2166AC",
  "ERG.CON" = "#F4A582",
  "ERG.IK1" = "#B2182B",
  "ATAC-seq.CON" = "#D1B2FF",
  "ATAC-seq.IK1" = "#5E239D"
)

profiles[
  ,
  color_group := paste(
    assay,
    condition,
    sep = "."
  )
]

p <- ggplot(
  profiles,
  aes(
    x = position_kb,
    y = signal,
    color = color_group
  )
) +
  geom_line(
    linewidth = 0.65
  ) +
  facet_grid(
    rows = vars(group),
    cols = vars(assay),
    scales = "free_y",
    switch = "y"
  ) +
  scale_color_manual(
    values = colors,
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = c(-2.5, 0, 2.5),
    labels = c("-2.5", "0", "2.5"),
    limits = c(-2.5, 2.5),
    expand = c(0, 0)
  ) +
  labs(
    x = "Distance from center (kb)",
    y = "Mean signal (RPM)"
  ) +
  theme_classic(base_size = 8) +
  theme(
    strip.background = element_rect(
      fill = "grey85",
      color = "grey40",
      linewidth = 0.35
    ),
    strip.text.x = element_text(
      size = 9,
      face = "bold"
    ),
    strip.text.y.left = element_text(
      size = 8
    ),
    panel.border = element_rect(
      fill = NA,
      color = "grey40",
      linewidth = 0.35
    ),
    panel.spacing = grid::unit(0.8, "mm"),
    axis.text = element_text(size = 7),
    axis.title = element_text(size = 8)
  )

ggsave(
  file.path(
    outdir,
    "Figure4B_signal_profiles.pdf"
  ),
  p,
  width = 4.6,
  height = 5.7
)

ggsave(
  file.path(
    outdir,
    "Figure4B_signal_profiles.png"
  ),
  p,
  width = 4.6,
  height = 5.7,
  dpi = 300,
  bg = "white"
)

cat(
  "Rows:", nrow(profiles), "\n",
  "Groups:", paste(levels(profiles$group), collapse = " "), "\n",
  "Samples:", uniqueN(profiles$sample), "\n",
  "Bins/profile:", uniqueN(profiles$bin), "\n"
)
