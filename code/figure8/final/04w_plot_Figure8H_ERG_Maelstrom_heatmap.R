#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggseqlogo)
})

infile <- "output/figure8/final/maelstrom_ERG_Opposite_vs_Concordant/final.out.txt"
pfm_file <- "output/figure8/final/maelstrom_ERG_Opposite_vs_Concordant/nonredundant.motifs.pfm"
outdir <- "output/figure8/final"
srcdir <- file.path(outdir, "source_data")

x <- fread(infile)
setnames(x, 1L, "motif")
x[, delta_z := `z-score Opposite` - `z-score Concordant`]
x[, abs_delta_z := abs(delta_z)]
setorder(x, -abs_delta_z)

keep <- c(
  "GM.5.0.C2H2_ZF.0110",
  "GM.5.0.C2H2_ZF.0128",
  "GM.5.0.C2H2_ZF.0290",
  "GM.5.0.Forkhead.0055",
  "GM.5.0.GATA.0018",
  "GM.5.0.bZIP.0091",
  "GM.5.0.IRF.0007"
)

d <- x[motif %chin% keep]

d[, display_label := fifelse(
  motif == "GM.5.0.C2H2_ZF.0110", "RUNX1/MECOM-like 1",
  fifelse(
    motif == "GM.5.0.C2H2_ZF.0128", "RUNX1/MECOM-like 2",
    fifelse(
      motif == "GM.5.0.C2H2_ZF.0290", "YY1",
      fifelse(
        motif == "GM.5.0.Forkhead.0055", "Forkhead",
        fifelse(
          motif == "GM.5.0.GATA.0018", "GATA",
          fifelse(
            motif == "GM.5.0.bZIP.0091", "MAF",
            "IRF1/IRF2"
          )
        )
      )
    )
  )
)]

d <- d[order(-delta_z)]
d[, row_id := .I]

read_gimme_pfm <- function(file) {
  z <- readLines(file)
  hdr <- grep("^>", z)

  if (!length(hdr)) {
    stop("No motif headers found: ", file)
  }

  ans <- vector("list", length(hdr))

  for (i in seq_along(hdr)) {
    first <- hdr[i] + 1L
    last <- if (i < length(hdr)) hdr[i + 1L] - 1L else length(z)

    motif_id <- sub("^>[[:space:]]*", "", z[hdr[i]])
    motif_id <- strsplit(motif_id, "[[:space:]]+")[[1]][1]

    lines <- z[first:last]
    lines <- lines[nzchar(trimws(lines))]

    mat <- do.call(
      rbind,
      lapply(lines, function(v) {
        as.numeric(strsplit(trimws(v), "[[:space:]]+")[[1]])
      })
    )

    if (ncol(mat) != 4L) {
      stop("Expected A/C/G/T columns for ", motif_id)
    }

    mat <- t(mat)
    rownames(mat) <- c("A", "C", "G", "T")

    ans[[i]] <- mat
    names(ans)[i] <- motif_id
  }

  ans
}

motif_map <- read_gimme_pfm(pfm_file)

missing <- setdiff(d$motif, names(motif_map))
if (length(missing)) {
  stop(
    "Missing motifs in PFM file: ",
    paste(missing, collapse = ", ")
  )
}

plot_dt <- melt(
  d,
  id.vars = c(
    "motif",
    "display_label",
    "row_id"
  ),
  measure.vars = c(
    "z-score Opposite",
    "z-score Concordant"
  ),
  variable.name = "group",
  value.name = "z_score"
)

plot_dt[, group := factor(
  group,
  levels = c(
    "z-score Opposite",
    "z-score Concordant"
  ),
  labels = c(
    "Opposite",
    "Concordant"
  )
)]

p_labels <- ggplot(
  d,
  aes(
    x = 1,
    y = factor(
      row_id,
      levels = rev(row_id)
    ),
    label = display_label
  )
) +
  geom_text(
    hjust = 1,
    size = 3.2,
    fontface = "italic"
  ) +
  xlim(0, 1) +
  theme_void()

logo_plots <- lapply(
  seq_len(nrow(d)),
  function(i) {
    mat <- motif_map[[d$motif[i]]]

    ggseqlogo(
      mat,
      method = "bits"
    ) +
      scale_x_continuous(
        expand = expansion(add = 0.75)
      ) +
      coord_cartesian(
        clip = "off"
      ) +
      theme_void() +
      theme(
        plot.margin = margin(
          2, 6, 2, 6
        )
      )
  }
)

p_logos <- wrap_plots(
  logo_plots,
  ncol = 1
) +
  plot_layout(
    heights = rep(
      1,
      length(logo_plots)
    )
  )

p_heat <- ggplot(
  plot_dt,
  aes(
    x = group,
    y = factor(
      row_id,
      levels = rev(d$row_id)
    ),
    fill = z_score
  )
) +
  geom_tile(
    color = "black",
    linewidth = 0.35
  ) +
  geom_text(
    aes(
      label = sprintf("%.1f", z_score)
    ),
    size = 3.0
  ) +
  scale_fill_gradient2(
    low = "#3B4CC0",
    mid = "white",
    high = "#B40426",
    midpoint = 0,
    limits = c(-3.5, 3.5),
    oob = scales::squish,
    name = "Maelstrom\nz-score"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(
    base_size = 9
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),
    legend.title = element_text(
      size = 8
    ),
    legend.text = element_text(
      size = 7
    )
  )

p <- p_labels + p_logos + p_heat +
  plot_layout(
    widths = c(
      1.55,
      1.35,
      1.65
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure8H_ERG_Opposite_vs_Concordant_Maelstrom.pdf"
  ),
  p,
  width = 5.8,
  height = 3.6,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "Figure8H_ERG_Opposite_vs_Concordant_Maelstrom.png"
  ),
  p,
  width = 5.8,
  height = 3.6,
  dpi = 400,
  bg = "white"
)

fwrite(
  d,
  file.path(
    srcdir,
    "Figure8H_ERG_Opposite_vs_Concordant_Maelstrom_displayed.tsv"
  ),
  sep = "\t"
)

cat("Wrote vector-logo Maelstrom panel.\n")
