suppressPackageStartupMessages({
  library(grid)
  library(gridGraphics)
  library(cowplot)
  library(ggplot2)
})

source("code/figure6/01_plot_Figure6AB_histone_differential_and_chord.R")

inset_env <- new.env(parent = globalenv())

sys.source(
  "code/figure6/03_plot_Figure6B_bound_overlap_inset.R",
  envir = inset_env
)

ggplot_names <- Filter(
  function(object_name) {
    inherits(get(object_name, envir = inset_env), "ggplot")
  },
  ls(envir = inset_env)
)

if (length(ggplot_names) == 0) {
  stop("No ggplot object was found in the inset script.")
}

inset_plot <- get(
  ggplot_names[length(ggplot_names)],
  envir = inset_env
)

chord_grob <- grid::grid.grabExpr(
  gridGraphics::grid.echo(
    function() plot_chord(),
    newpage = FALSE
  )
)

# A 14 × 6.5-inch canvas. The chord occupies a square 6.5 × 6.5-inch area.
combined <- cowplot::ggdraw() +
  cowplot::draw_grob(
    chord_grob,
    x = 0,
    y = 0,
    width = 6.5 / 14,
    height = 1
  ) +
  cowplot::draw_plot(
    inset_plot,
    x = 6.3 / 14,
    y = 0.03,
    width = 7.7 / 14,
    height = 0.94
  )

ggsave(
  "output/figure6/Figure6B_chord_and_bound_overlap_inset.pdf",
  combined,
  width = 14,
  height = 6.5,
  units = "in",
  device = cairo_pdf
)

ggsave(
  "output/figure6/Figure6B_chord_and_bound_overlap_inset.png",
  combined,
  width = 14,
  height = 6.5,
  units = "in",
  dpi = 600
)

message(
  "Wrote: output/figure6/Figure6B_chord_and_bound_overlap_inset.pdf"
)
