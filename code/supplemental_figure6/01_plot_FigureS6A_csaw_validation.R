#!/usr/bin/env Rscript

suppressWarnings(suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(tidyverse)
  library(chiptsne2)
  library(seqsetvis)
  library(ssvRecipes)
  library(cowplot)
  library(IKdata)
}))

options(mc.cores = 20)

get_rel_widths_compat <- function(my_plots, sync_width = FALSE) {
  stopifnot(is.list(my_plots))

  my_grobs <- lapply(my_plots, function(x) {

    if (grid::is.grob(x)) {
      return(x)
    }

    if (inherits(x, "ggplot")) {
      return(ggplot2::ggplotGrob(x))
    }

    if (is.list(x)) {
      grob_ok <- vapply(
        x,
        grid::is.grob,
        logical(1)
      )

      if (any(grob_ok)) {
        grobs <- x[grob_ok]

        nonzero <- !vapply(
          grobs,
          function(g) inherits(g, "zeroGrob"),
          logical(1)
        )

        if (any(nonzero)) {
          return(grobs[[which(nonzero)[1]]])
        }

        return(grobs[[1]])
      }
    }

    cowplot::as_grob(x)
  })

  val <- if (sync_width) "widths" else "heights"

  dim_sizes <- lapply(
    my_grobs,
    function(gt) gt[[val]]
  )

  vapply(
    dim_sizes,
    function(x) {
      sum(
        vapply(
          x,
          function(xx) as.numeric(xx),
          numeric(1)
        )
      )
    },
    numeric(1)
  )
}

unlockBinding(
  "get_rel_widths",
  asNamespace("chiptsne2")
)

assign(
  "get_rel_widths",
  get_rel_widths_compat,
  envir = asNamespace("chiptsne2")
)

lockBinding(
  "get_rel_widths",
  asNamespace("chiptsne2")
)


project_dir <- normalizePath(".", mustWork = TRUE)

region_dir <- file.path(
  project_dir,
  "data",
  "supplemental_figure6_histone",
  "csaw_validation"
)

metadata_dir <- file.path(
  region_dir,
  "input_metadata"
)

outdir <- file.path(
  project_dir,
  "output",
  "supplemental_figure6_histone"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

sel_from <- "GFP"
sel_to <- "IK"

invisible(capture.output(
  chip_cfg_dt <- suppressMessages(
    IKdata::chipseq.setup_FEbw_files(
      keep_class = "ok"
    )
  ),
  type = "output"
))

invisible(capture.output(
  cutnrun_cfg_dt <- suppressMessages(
    IKdata::cutnrun.setup_RPKMbw_files()
  ),
  type = "output"
))
cutnrun_cfg_dt <- cutnrun_cfg_dt[
  cell == "MXP5"
]

bw_cap_dt <- rbind(
  chip_cfg_dt[, .(
    cell,
    treatment,
    mark,
    rep,
    round,
    y_cap_value
  )],
  cutnrun_cfg_dt[, .(
    cell,
    treatment,
    mark,
    rep,
    round,
    y_cap_value
  )],
  fill = TRUE
) %>%
  unique(
    by = c(
      "cell",
      "treatment",
      "mark",
      "rep",
      "round"
    )
  )

my_validate_csaw_plots <- function(
  sel_bw_dt,
  csaw_gr,
  sel_m
) {

  csaw_dt <- as.data.table(
    csaw_gr
  )

  cnt_dt <- csaw_dt[
    ,
    .N,
    .(direction)
  ]

  p_cnt <- ggplot(
    cnt_dt,
    aes(
      x = direction,
      fill = direction,
      y = N,
      label = N
    )
  ) +
    geom_col() +
    geom_label(
      vjust = 1,
      nudge_y = -0.1 * max(cnt_dt$N),
      fill = "white"
    ) +
    theme_classic() +
    scale_fill_manual(
      values = c(
        "down" = "blue",
        "mixed" = "gray",
        "up" = "red"
      )
    ) +
    labs(
      title = "number of DB calls",
      subtitle = paste(
        sum(cnt_dt$N),
        "results"
      )
    ) +
    guides(
      fill = "none"
    )

  p_w <- ggplot(
    csaw_dt,
    aes(x = width)
  ) +
    geom_histogram(
      color = "gray90",
      fill = "gray30"
    ) +
    scale_x_continuous(
      labels = function(x) {
        paste(
          x / 1e3,
          "kb"
        )
      }
    ) +
    theme_classic() +
    labs(
      title = "width of csaw DB regions"
    )

  p_vol <- ggplot(
    csaw_dt,
    aes(
      x = best.logFC,
      y = -log10(FDR),
      color = direction
    )
  ) +
    geom_point(
      size = 0.4
    ) +
    theme_classic() +
    labs(
      title = "volcano of csaw DB regions"
    ) +
    scale_color_manual(
      values = c(
        "down" = "blue",
        "mixed" = "gray",
        "up" = "red"
      )
    )

  csaw_gr <- resize(
    csaw_gr,
    width = 2 * width(csaw_gr),
    fix = "center"
  )

  n_peaks <- 5000

  if (n_peaks > length(csaw_gr)) {

    qgr <- csaw_gr

  } else {

    skips <- floor(
      length(csaw_gr) /
        n_peaks
    )

    fetch_i <- seq(
      1,
      length(csaw_gr),
      by = skips
    )

    qgr <- csaw_gr[
      fetch_i
    ]
  }

  qgr <- seqsetvis::prepare_fetch_GRanges_names(
    qgr
  )

  prof_list <- lapply(
    seq_len(nrow(sel_bw_dt)),
    function(i) {

      message(
        "Fetching ",
        sel_bw_dt$label[[i]]
      )

      x <- seqsetvis::ssvFetchBigwig(
        file_paths = sel_bw_dt$file[[i]],
        qgr = qgr,
        win_size = 20,
        win_method = "summary",
        return_data.table = TRUE,
        n_region_splits = 20
      )

      x[, label := sel_bw_dt$label[[i]]]

      x
    }
  )

  prof_dt <- data.table::rbindlist(
    prof_list,
    use.names = TRUE,
    fill = TRUE
  )

  if (!"label" %in% names(prof_dt)) {
    if (!"sample" %in% names(prof_dt)) {
      stop(
        "ssvFetchBigwig output contains neither 'label' nor 'sample'. Columns: ",
        paste(names(prof_dt), collapse = ", ")
      )
    }

    prof_dt[, label := sample]
  }

  prof_dt$sample <- NULL

  prof_dt <- translateSSVtoCT2(
    prof_dt
  )

  ct2 <- ChIPtsne2.from_tidy(
    prof_dt,
    query_gr = qgr,
    sample_metadata = sel_bw_dt,
    name_VAR = "label"
  )

  ct2 <- setValueVariable(
    ct2,
    "FE"
  )

  ct2 <- setPositionVariable(
    ct2,
    "relative position in DB region"
  )

  ct2 <- normalizeSignalCapValue(
    ct2,
    signal_cap_VAR = "y_cap_value"
  )

  ct2 <- sortRegions(
    ct2,
    sort_strategy = "sort",
    group_VAR = "direction"
  )

  p_abs <- plotSignalHeatmap(
    ct2,
    group_VARS = "direction",
    sort_strategy = "none",
    relative_heatmap_width = 0.7,
    relative_heatmap_height = 0.8,
    name_FUN = function(x) {
      gsub(
        " ",
        "\n",
        x
      )
    },
    heatmap_format_FUN = function(p) {
      p +
        scale_x_continuous(
          breaks = c(
            -0.25,
            0.25
          ),
          labels = c(
            "DB start",
            "DB end"
          )
        )
    }
  )

  ct2.by_cell <- split(
    ct2,
    "treatment"
  )

  ct2.by_cell <- swapNameVariable(
    ct2.by_cell,
    "rep"
  )

  ct2.by_cell[[sel_from]] <-
    ct2.by_cell[[sel_from]][
      ,
      colnames(
        ct2.by_cell[[sel_to]]
      )
    ]

  ct2.diff <-
    ct2.by_cell[[sel_to]] -
    ct2.by_cell[[sel_from]]

  p_diff <- plotSignalHeatmap(
    ct2.diff,
    group_VARS = "direction",
    sort_strategy = "none",
    relative_heatmap_width = 0.7,
    relative_heatmap_height = 0.8,
    name_FUN = function(x) {
      gsub(
        " ",
        "\n",
        x
      )
    },
    heatmap_fill_limits = c(
      -0.2,
      0.2
    ),
    heatmap_colors = c(
      "blue",
      "white",
      "red"
    ),
    heatmap_format_FUN = function(p) {
      p +
        scale_x_continuous(
          breaks = c(
            -0.25,
            0.25
          ),
          labels = c(
            "DB start",
            "DB end"
          )
        )
    }
  )

  # Original script used ssvRecipes::sync_height() here.
  # This is incompatible with the current plotSignalHeatmap/cowplot objects,
  # so assemble the two original plots directly.
  pg_heats <- cowplot::plot_grid(
    p_abs +
      labs(
        title = "csaw regions grouped by direction"
      ),
    p_diff,
    nrow = 1,
    rel_widths = c(
      2,
      1
    ),
    align = "h",
    axis = "tb"
  )

  pg_r1 <- cowplot::plot_grid(
    p_cnt,
    p_w,
    p_vol,
    nrow = 1
  )

  pg_all <- cowplot::plot_grid(
    pg_r1,
    pg_heats,
    nrow = 2,
    rel_heights = c(
      1,
      2
    )
  )

  p_title <- ggplot() +
    labs(
      title = paste(
        sel_m,
        ": from CON to IK1"
      )
    ) +
    theme_void()

  cowplot::plot_grid(
    p_title,
    pg_all,
    rel_heights = c(
      1,
      10
    ),
    ncol = 1
  )
}

panel_config <- tribble(
  ~mark, ~assay,
  "H3K27ac", "ChIPseq",
  "H3K4me1", "ChIPseq",
  "H3K4me3", "CUT&RUN",
  "H3K27me3", "CUT&RUN",
  "H3K9me3", "CUT&RUN",
  "H3K36me3", "ChIPseq"
)

plots <- list()

for (i in seq_len(
  nrow(panel_config)
)) {

  sel_m <- panel_config$mark[[i]]
  assay <- panel_config$assay[[i]]

  message(
    "Processing ",
    sel_m
  )

  region_file <- file.path(
    region_dir,
    paste0(
      sel_m,
      "_csaw_validation_regions.csv"
    )
  )

  input_file <- file.path(
    metadata_dir,
    paste0(
      sel_m,
      "_input_dt.csv"
    )
  )

  stopifnot(
    file.exists(region_file),
    file.exists(input_file)
  )

  csaw_dt <- fread(
    region_file
  )

  csaw_gr <- GRanges(
    csaw_dt
  )

  sel_bw_dt <- fread(
    input_file
  )

  setnames(
    sel_bw_dt,
    c(
      "file",
      "bw"
    ),
    c(
      "bam",
      "file"
    )
  )

  if (!"name" %in%
      names(sel_bw_dt)) {

    sel_bw_dt[
      ,
      name := paste(
        cell,
        treatment,
        mark,
        rep,
        round
      )
    ]
  }

  if ("y_cap_value" %in%
      names(sel_bw_dt)) {

    sel_bw_dt[
      ,
      y_cap_value := NULL
    ]
  }

  sel_bw_dt <- merge(
    sel_bw_dt,
    bw_cap_dt,
    by = c(
      "cell",
      "treatment",
      "mark",
      "rep",
      "round"
    ),
    all.x = TRUE,
    sort = FALSE
  )

  if (anyNA(sel_bw_dt$y_cap_value)) {
    stop(
      "Missing y_cap_value for: ",
      paste(
        sel_bw_dt[
          is.na(y_cap_value),
          paste(
            cell,
            treatment,
            mark,
            rep,
            round
          )
        ],
        collapse = "; "
      )
    )
  }

  sel_bw_dt[
    ,
    label := name
  ]

  sel_bw_dt[
    ,
    rep := paste(
      rep,
      round
    )
  ]

  p <- my_validate_csaw_plots(
    sel_bw_dt,
    csaw_gr,
    sel_m
  )

  plots[[sel_m]] <- p

  ggsave(
    file.path(
      outdir,
      paste0(
        "FigureS6A_",
        sel_m,
        "_validation.pdf"
      )
    ),
    p,
    width = 8,
    height = 7
  )
}

combined <- cowplot::plot_grid(
  plots[["H3K27ac"]],
  plots[["H3K4me1"]],
  plots[["H3K4me3"]],
  plots[["H3K27me3"]],
  plots[["H3K9me3"]],
  plots[["H3K36me3"]],
  ncol = 2
)

ggsave(
  file.path(
    outdir,
    "FigureS6A_csaw_validation.pdf"
  ),
  combined,
  width = 16,
  height = 21,
  units = "in"
)

message(
  "Figure written to: ",
  file.path(
    outdir,
    "FigureS6A_csaw_validation.pdf"
  )
)
