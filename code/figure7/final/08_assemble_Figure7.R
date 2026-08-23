#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(grid)
  library(png)
})

indir <- "output/figure7/final"
outdir <- "output/figure7/final"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

panel_files <- c(
  "03" = file.path(
    indir,
    "Figure7_03_ERG_CRISPRi_volcano.png"
  ),
  "04" = file.path(
    indir,
    "Figure7_04_IK1_ERG_concordance.png"
  ),
  "05" = file.path(
    indir,
    "Figure7_05_ERG_rescue_module.png"
  ),
  "06" = file.path(
    indir,
    "Figure7_06_selected_rescue_genes.png"
  ),
  "07" = file.path(
    indir,
    "Figure7_07_chromatin_enrichment.png"
  )
)

inventory <- data.frame(
  panel = names(panel_files),
  file = unname(panel_files),
  exists = file.exists(unname(panel_files)),
  stringsAsFactors = FALSE
)

cat("\n===== PANEL INVENTORY =====\n")
print(inventory, row.names = FALSE)

write.table(
  inventory,
  file.path(
    outdir,
    "Figure7_panel_inventory.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (any(!inventory$exists)) {
  stop(
    "Missing panel PNGs: ",
    paste(
      inventory$panel[!inventory$exists],
      collapse = ", "
    )
  )
}

read_png_grob <- function(path) {

  img <- png::readPNG(path)

  rasterGrob(
    img,
    interpolate = TRUE
  )
}

g03 <- read_png_grob(panel_files["03"])
g04 <- read_png_grob(panel_files["04"])
g05 <- read_png_grob(panel_files["05"])
g06 <- read_png_grob(panel_files["06"])
g07 <- read_png_grob(panel_files["07"])

## ------------------------------------------------------------
## QC layout
##
## row 1: 03 | 04
## row 2: 05 | 06
## row 3: 07 full width
##
## This is only for visual QC.
## Individual PDFs remain the Illustrator/vector sources.
## ------------------------------------------------------------

png_out <- file.path(
  outdir,
  "Figure7_03-07_assembled_QC.png"
)

png(
  filename = png_out,
  width = 3600,
  height = 3200,
  res = 300,
  bg = "white"
)

grid.newpage()

pushViewport(
  viewport(
    layout = grid.layout(
      nrow = 3,
      ncol = 2,
      heights = unit(
        c(1, 1, 0.95),
        "null"
      ),
      widths = unit(
        c(1, 1),
        "null"
      )
    )
  )
)

draw_panel <- function(
  grob,
  row,
  col,
  colspan = 1
) {

  pushViewport(
    viewport(
      layout.pos.row = row,
      layout.pos.col =
        col:(col + colspan - 1)
    )
  )

  grid.draw(grob)

  popViewport()
}

draw_panel(
  g03,
  row = 1,
  col = 1
)

draw_panel(
  g04,
  row = 1,
  col = 2
)

draw_panel(
  g05,
  row = 2,
  col = 1
)

draw_panel(
  g06,
  row = 2,
  col = 2
)

draw_panel(
  g07,
  row = 3,
  col = 1,
  colspan = 2
)

dev.off()

cat("\n===== ASSEMBLY =====\n")
cat("PNG:", png_out, "\n")
cat(
  "QC assembly complete using base R/grid only.\n",
  "No ImageMagick or PDF rasterization used.\n",
  sep = ""
)
