suppressPackageStartupMessages({
  library(pdftools)
  library(magick)
  library(patchwork)
  library(ggplot2)
})

figdir <- "output/figure3/figures"

pdfs <- c(
  IKAROS = file.path(figdir, "Figure3B_IKAROS_heatmap.pdf"),
  ERG    = file.path(figdir, "Figure3B_ERG_heatmap.pdf"),
  ATAC   = file.path(figdir, "Figure3B_ATAC_heatmap.pdf")
)

profile_pdf <- file.path(
  figdir,
  "Figure3B_signal_profiles.pdf"
)

stopifnot(
  all(file.exists(pdfs)),
  file.exists(profile_pdf)
)

pdf_to_png <- function(path, dpi = 300) {
  img <- image_read_pdf(path, density = dpi)
  image_trim(img)
}

imgs <- lapply(pdfs, pdf_to_png)
profile_img <- pdf_to_png(profile_pdf)

make_panel <- function(img, title) {
  ggplot() +
    annotation_raster(
      as.raster(img),
      xmin = 0,
      xmax = 1,
      ymin = 0,
      ymax = 1
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(0, 1),
      expand = FALSE
    ) +
    labs(title = title) +
    theme_void() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 10,
        face = "bold"
      ),
      plot.margin = margin(0, 0, 0, 0)
    )
}

p_ik <- make_panel(imgs$IKAROS, "IKAROS")
p_er <- make_panel(imgs$ERG, "ERG")
p_at <- make_panel(imgs$ATAC, "ATAC-seq")
p_pr <- make_panel(profile_img, "")

heatmaps <- p_ik | p_er | p_at

final <- heatmaps | p_pr +
  plot_layout(
    widths = c(1.75, 1.45)
  )

ggsave(
  file.path(
    figdir,
    "Figure3B_composite.pdf"
  ),
  final,
  width = 10.5,
  height = 7.2
)

ggsave(
  file.path(
    figdir,
    "Figure3B_composite.png"
  ),
  final,
  width = 10.5,
  height = 7.2,
  dpi = 300,
  bg = "white"
)

message("Wrote Figure 3B composite.")
