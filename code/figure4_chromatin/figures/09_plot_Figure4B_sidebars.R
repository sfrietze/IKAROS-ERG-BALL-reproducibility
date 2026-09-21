#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "output/figure4_chromatin/source_data/Figure4B_DAR_DEG_overlap_counts.tsv"
outdir <- "output/figure4_chromatin/figures"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

dt <- fread(infile)

dt[, Cluster := factor(
  Cluster,
  levels = paste0("C", 1:6)
)]

dt[, Type := factor(
  Type,
  levels = c("DAR", "DEG")
)]

dt[, Status := factor(
  Status,
  levels = c(
    "OPEN",
    "CLOSED",
    "UPREGULATED",
    "DOWNREGULATED"
  )
)]

fill_values <- c(
  OPEN = "#B79AC8",
  CLOSED = "#762A83",
  UPREGULATED = "#9E1B1B",
  DOWNREGULATED = "#0B78B4"
)

p <- ggplot(
  dt,
  aes(
    x = Type,
    y = Count,
    fill = Status
  )
) +
  geom_col(
    width = 0.72,
    color = "black",
    linewidth = 0.3
  ) +
  facet_grid(
    rows = vars(Cluster),
    scales = "free_y",
    switch = "y"
  ) +
  scale_fill_manual(
    values = fill_values,
    breaks = c(
      "OPEN",
      "CLOSED",
      "UPREGULATED",
      "DOWNREGULATED"
    )
  ) +
  labs(
    x = NULL,
    y = "Number of DARs/DEGs",
    fill = NULL
  ) +
  theme_classic(base_size = 8) +
  theme(
    strip.background = element_rect(
      fill = "grey85",
      color = "grey35",
      linewidth = 0.35
    ),
    strip.text.y.left = element_text(
      size = 8
    ),
    panel.border = element_rect(
      fill = NA,
      color = "grey35",
      linewidth = 0.35
    ),
    panel.spacing = grid::unit(0.8, "mm"),
    axis.text.x = element_text(
      size = 7
    ),
    axis.text.y = element_text(
      size = 7
    ),
    axis.title.y = element_text(
      size = 8
    ),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    legend.key.size = grid::unit(3.5, "mm")
  )

ggsave(
  file.path(
    outdir,
    "Figure4B_DAR_DEG_sidebars.pdf"
  ),
  p,
  width = 2.6,
  height = 6.1
)

ggsave(
  file.path(
    outdir,
    "Figure4B_DAR_DEG_sidebars.png"
  ),
  p,
  width = 2.6,
  height = 6.1,
  dpi = 300,
  bg = "white"
)

message("Wrote Figure 4B DAR/DEG sidebars.")
