suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

figure_dir <- "output/figure4_chromatin/figures"
source_dir <- "output/figure4_chromatin/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

count_bed <- function(path) {
  nrow(
    fread(
      path,
      header = FALSE,
      select = 1
    )
  )
}

ikaros_counts <- c(
  CON_specific = count_bed(
    "data/figure4_chromatin/ikaros/IKAROS_CON_specific.bed"
  ),
  shared = count_bed(
    "data/figure4_chromatin/ikaros/IKAROS_shared.bed"
  ),
  IK1_specific = count_bed(
    "data/figure4_chromatin/ikaros/IKAROS_IK1_specific.bed"
  )
)

erg_counts <- c(
  CON_specific = count_bed(
    "output/figure4_chromatin/peak_groups/ERG_CON_specific.bed"
  ),
  shared = count_bed(
    "output/figure4_chromatin/peak_groups/ERG_shared_overlap_instances.bed"
  ),
  IK1_specific = count_bed(
    "output/figure4_chromatin/peak_groups/ERG_IK1_specific.bed"
  )
)

stopifnot(
  identical(
    unname(ikaros_counts),
    c(1228L, 881L, 2253L)
  ),
  identical(
    unname(erg_counts),
    c(996L, 1107L, 155L)
  )
)

circle <- function(
  x0,
  y0,
  r,
  group,
  fill
) {
  theta <- seq(
    0,
    2 * pi,
    length.out = 300
  )

  data.table(
    x = x0 + r * cos(theta),
    y = y0 + r * sin(theta),
    group = group,
    fill = fill
  )
}

circles <- rbindlist(
  list(
    circle(
      -0.55, 5.6, 1.00,
      "IKAROS_CON",
      "#56B7D9"
    ),
    circle(
      0.55, 5.6, 1.18,
      "IKAROS_IK1",
      "#5754A6"
    ),
    circle(
      -0.48, 2.6, 1.00,
      "ERG_CON",
      "#CF4C9B"
    ),
    circle(
      0.52, 2.6, 0.78,
      "ERG_IK1",
      "#EF91A6"
    ),
    circle(
      -0.75, -0.75, 1.12,
      "bottom_IK_CON",
      "#56B7D9"
    ),
    circle(
      0.72, -0.75, 1.20,
      "bottom_IK_IK1",
      "#5754A6"
    ),
    circle(
      -0.27, 0.05, 0.92,
      "bottom_ERG_CON",
      "#CF4C9B"
    ),
    circle(
      0.38, 0.17, 0.96,
      "bottom_ERG_IK1",
      "#EF91A6"
    )
  )
)

p <- ggplot(
  circles,
  aes(
    x = x,
    y = y,
    group = group,
    fill = fill
  )
) +
  geom_polygon(
    color = "grey35",
    linewidth = 0.45,
    alpha = 0.72
  ) +
  scale_fill_identity() +
  annotate(
    "text",
    x = 0,
    y = 7.05,
    label = "IKAROS",
    fontface = "bold",
    size = 5
  ) +
  annotate(
    "text",
    x = -0.93,
    y = 5.6,
    label = paste0(
      "CON\n",
      format(
        ikaros_counts["CON_specific"],
        big.mark = ","
      )
    ),
    size = 3.7
  ) +
  annotate(
    "text",
    x = 0,
    y = 5.6,
    label = format(
      ikaros_counts["shared"],
      big.mark = ","
    ),
    color = "white",
    size = 3.7
  ) +
  annotate(
    "text",
    x = 0.95,
    y = 5.6,
    label = paste0(
      "IK1\n",
      format(
        ikaros_counts["IK1_specific"],
        big.mark = ","
      )
    ),
    size = 3.7
  ) +
  annotate(
    "text",
    x = 0,
    y = 4.05,
    label = "ERG",
    fontface = "bold",
    size = 5
  ) +
  annotate(
    "text",
    x = -0.90,
    y = 2.6,
    label = paste0(
      "CON\n",
      format(
        erg_counts["CON_specific"],
        big.mark = ","
      )
    ),
    size = 3.7
  ) +
  annotate(
    "text",
    x = 0.02,
    y = 2.6,
    label = format(
      erg_counts["shared"],
      big.mark = ","
    ),
    color = "white",
    size = 3.7
  ) +
  annotate(
    "text",
    x = 0.82,
    y = 2.6,
    label = paste0(
      "IK1\n",
      format(
        erg_counts["IK1_specific"],
        big.mark = ","
      )
    ),
    size = 3.7
  ) +
  annotate(
    "text",
    x = -1.10,
    y = -0.90,
    label = "C1",
    size = 4
  ) +
  annotate(
    "text",
    x = 1.08,
    y = -0.90,
    label = "C2",
    size = 4
  ) +
  annotate(
    "text",
    x = 0,
    y = -0.30,
    label = "C3",
    fontface = "bold",
    size = 4
  ) +
  annotate(
    "text",
    x = -0.82,
    y = 0.35,
    label = "C4",
    size = 4
  ) +
  annotate(
    "text",
    x = 1.02,
    y = 0.55,
    label = "C5",
    size = 4
  ) +
  annotate(
    "text",
    x = 0.27,
    y = 0.85,
    label = "C6",
    size = 4
  ) +
  coord_fixed(
    xlim = c(-2.1, 2.1),
    ylim = c(-2.15, 7.45),
    clip = "off"
  ) +
  theme_void()

ggsave(
  file.path(
    figure_dir,
    "Figure4A_peak_overlap.pdf"
  ),
  p,
  width = 4.0,
  height = 8.5
)

ggsave(
  file.path(
    figure_dir,
    "Figure4A_peak_overlap.png"
  ),
  p,
  width = 4.0,
  height = 8.5,
  dpi = 400,
  bg = "white"
)

source_data <- rbindlist(
  list(
    data.table(
      factor = "IKAROS",
      category = c(
        "CON-specific",
        "shared",
        "IK1-specific"
      ),
      count = unname(
        ikaros_counts
      )
    ),
    data.table(
      factor = "ERG",
      category = c(
        "CON-specific",
        "shared_overlap_instances",
        "IK1-specific"
      ),
      count = unname(
        erg_counts
      )
    )
  )
)

fwrite(
  source_data,
  file.path(
    source_dir,
    "Figure4A_peak_overlap_source_data.tsv"
  ),
  sep = "\t"
)

print(source_data)
