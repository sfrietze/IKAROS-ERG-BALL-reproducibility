#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(pheatmap)
  library(RColorBrewer)
})

project_dir <- normalizePath(".", mustWork = TRUE)

infile <- file.path(
  project_dir,
  "data",
  "figure7",
  "Figure7B_HiChIP_differential_loops.rds"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure7",
  "final"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

dt <- as.data.table(
  readRDS(infile)
)

class_file <- file.path(
  project_dir,
  "output",
  "figure7",
  "source_data",
  "Figure7A_H3K27ac_HiChIP_loop_class_assignments.tsv"
)

class_dt <- fread(class_file)

stopifnot(
  all(
    c(
      "chr1",
      "start1",
      "end1",
      "chr2",
      "start2",
      "end2",
      "plot_class"
    ) %in% names(class_dt)
  )
)

class_consensus <- class_dt[
  ,
  .(
    Class = {
      x <- unique(
        plot_class[
          !is.na(plot_class) &
          plot_class != ""
        ]
      )

      if (length(x) == 1L) {
        x
      } else {
        "Other"
      }
    }
  ),
  by = .(
    chr1,
    start1,
    end1,
    chr2,
    start2,
    end2
  )
]

dt[
  class_consensus,
  on = .(
    chr1,
    start1,
    end1,
    chr2,
    start2,
    end2
  ),
  Class := i.Class
]

dt[
  is.na(Class) |
  !Class %chin% c(
    "P-P",
    "P-E",
    "E-E",
    "S-P",
    "S-E",
    "Other"
  ),
  Class := "Other"
]

cc_cols <- c(
  "CTRL_rep1_RawCC",
  "CTRL_rep2_RawCC",
  "IK1_rep1_RawCC",
  "IK1_rep2_RawCC"
)

stopifnot(
  all(
    c(
      "chr1",
      "start1",
      "end1",
      "chr2",
      "start2",
      "end2",
      "logFC",
      "PValue",
      cc_cols
    ) %in% names(dt)
  )
)

dt[
  ,
  distance := abs(start2 - start1)
]

## Historical long-range differential-loop definition.
keep <- !is.na(dt$FDR) & dt$FDR < 0.05

meta <- copy(
  dt[keep]
)

meta[
  ,
  Direction := ifelse(
    logFC < 0,
    "Loss",
    "Gain"
  )
]

## TMM normalization is estimated using all tested loops,
## matching the historical analysis.
counts <- as.matrix(
  dt[, ..cc_cols]
)

dge <- DGEList(
  counts = counts
)

dge <- calcNormFactors(
  dge,
  method = "TMM"
)

logcpm_all <- cpm(
  dge,
  log = TRUE,
  prior.count = 1
)

mat <- logcpm_all[
  keep,
  ,
  drop = FALSE
]

## Row-centered/scaled signal for visualization.
z <- t(
  scale(
    t(mat)
  )
)

## Historical behavior: remove non-finite rows rather
## than replacing them with zero.
keep_var <- apply(
  z,
  1,
  function(x) all(is.finite(x))
)

z <- z[
  keep_var,
  ,
  drop = FALSE
]

meta <- meta[
  keep_var
]

## Loss first, strongest losses to weakest;
## then strongest gains to weakest.
ord <- c(
  which(
    meta$Direction == "Loss"
  )[
    order(
      meta[
        Direction == "Loss"
      ]$logFC
    )
  ],
  which(
    meta$Direction == "Gain"
  )[
    order(
      meta[
        Direction == "Gain"
      ]$logFC,
      decreasing = TRUE
    )
  ]
)

z <- z[
  ord,
  ,
  drop = FALSE
]

meta <- meta[
  ord
]

## Historical display scale.
z[z > 2.5] <- 2.5
z[z < -2.5] <- -2.5

colnames(z) <- c(
  "CON 1",
  "CON 2",
  "IK1 1",
  "IK1 2"
)

loss_n <- sum(
  meta$Direction == "Loss"
)

gain_n <- sum(
  meta$Direction == "Gain"
)

loss_label <- sprintf(
  "Loss (n = %s)",
  format(
    loss_n,
    big.mark = ","
  )
)

gain_label <- sprintf(
  "Gain (n = %s)",
  format(
    gain_n,
    big.mark = ","
  )
)

rownames(z) <- paste0(
  "loop_",
  seq_len(nrow(z))
)

class_levels <- c(
  "P-P",
  "P-E",
  "E-E",
  "S-P",
  "S-E",
  "Other"
)

meta[
  ,
  Class := factor(
    Class,
    levels = class_levels
  )
]

class_composition <- meta[
  ,
  .N,
  by = .(
    Direction,
    Class
  )
]

class_composition <- CJ(
  Direction = c(
    "Loss",
    "Gain"
  ),
  Class = class_levels,
  unique = TRUE
)[
  class_composition,
  on = .(
    Direction,
    Class
  )
]

class_composition[
  is.na(N),
  N := 0L
]

class_composition[
  ,
  Percent := 100 * N / sum(N),
  by = Direction
]

class_composition[
  ,
  Direction := factor(
    Direction,
    levels = c(
      "Loss",
      "Gain"
    )
  )
]

class_composition[
  ,
  Class := factor(
    Class,
    levels = class_levels
  )
]

setorder(
  class_composition,
  Direction,
  Class
)

composition_vector <- unlist(
  lapply(
    c(
      "Loss",
      "Gain"
    ),
    function(d) {
      zc <- class_composition[
        Direction == d
      ]

      unlist(
        mapply(
          rep,
          as.character(zc$Class),
          zc$N,
          SIMPLIFY = FALSE
        ),
        use.names = FALSE
      )
    }
  ),
  use.names = FALSE
)

stopifnot(
  length(composition_vector) == nrow(z)
)

row_anno <- data.frame(
  Class = factor(
    composition_vector,
    levels = class_levels
  ),
  Direction = factor(
    ifelse(
      meta$Direction == "Loss",
      loss_label,
      gain_label
    ),
    levels = c(
      loss_label,
      gain_label
    )
  ),
  row.names = rownames(z)
)

anno_colors <- list(
  Class = c(
    "P-P" = "#E41A1C",
    "P-E" = "#FF7F00",
    "E-E" = "#FFD92F",
    "S-P" = "#6A3D9A",
    "S-E" = "#8E63B6",
    "Other" = "#BDBDBD"
  ),
  Direction = setNames(
    c(
      "#377EB8",
      "#E41A1C"
    ),
    c(
      loss_label,
      gain_label
    )
  )
)

class_table <- dcast(
  class_composition,
  Class ~ Direction,
  value.var = "N",
  fill = 0
)

overall_mat <- as.matrix(
  class_table[
    ,
    .(
      Loss,
      Gain
    )
  ]
)

storage.mode(overall_mat) <- "integer"

rownames(overall_mat) <- as.character(
  class_table$Class
)

overall_test <- fisher.test(
  overall_mat,
  simulate.p.value = TRUE,
  B = 100000
)

class_stats <- rbindlist(
  lapply(
    class_levels,
    function(cl) {
      loss_in <- class_composition[
        Direction == "Loss" &
        Class == cl,
        N
      ]

      gain_in <- class_composition[
        Direction == "Gain" &
        Class == cl,
        N
      ]

      loss_out <- loss_n - loss_in
      gain_out <- gain_n - gain_in

      ft <- fisher.test(
        matrix(
          c(
            loss_in,
            loss_out,
            gain_in,
            gain_out
          ),
          nrow = 2,
          byrow = TRUE
        )
      )

      data.table(
        Class = cl,
        Loss_n = loss_in,
        Loss_percent = 100 * loss_in / loss_n,
        Gain_n = gain_in,
        Gain_percent = 100 * gain_in / gain_n,
        odds_ratio_Loss_vs_Gain = unname(ft$estimate),
        pvalue = ft$p.value
      )
    }
  )
)

class_stats[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

class_stats[
  ,
  overall_composition_fisher_p := overall_test$p.value
]

## Source data: normalized values and plotted z scores.
source_dt <- meta[
  ,
  .(
    chr1,
    start1,
    end1,
    chr2,
    start2,
    end2,
    distance,
    logFC,
    PValue,
    FDR,
    Direction,
    Class
  )
]

source_dt[
  ,
  `:=`(
    CTRL_rep1_logCPM = mat[keep_var, ][ord, 1],
    CTRL_rep2_logCPM = mat[keep_var, ][ord, 2],
    IK1_rep1_logCPM  = mat[keep_var, ][ord, 3],
    IK1_rep2_logCPM  = mat[keep_var, ][ord, 4],
    CTRL_rep1_z = z[, 1],
    CTRL_rep2_z = z[, 2],
    IK1_rep1_z  = z[, 3],
    IK1_rep2_z  = z[, 4]
  )
]

fwrite(
  source_dt,
  file.path(
    source_dir,
    "Figure7A_differential_loop_heatmap_source.tsv"
  ),
  sep = "\t"
)

fwrite(
  class_composition,
  file.path(
    source_dir,
    "Figure7A_differential_loop_class_composition.tsv"
  ),
  sep = "\t"
)

fwrite(
  class_stats,
  file.path(
    source_dir,
    "Figure7A_differential_loop_class_statistics.tsv"
  ),
  sep = "\t"
)

norm_dt <- data.table(
  sample = cc_cols,
  library_size = dge$samples$lib.size,
  TMM_factor = dge$samples$norm.factors,
  effective_library_size =
    dge$samples$lib.size *
    dge$samples$norm.factors
)

fwrite(
  norm_dt,
  file.path(
    source_dir,
    "Figure7A_TMM_normalization_factors.tsv"
  ),
  sep = "\t"
)

outfile <- file.path(
  outdir,
  "Figure7A_differential_loop_heatmap.pdf"
)

pdf(
  outfile,
  width = 4.2,
  height = 5.5
)

pheatmap(
  z,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_row = loss_n,
  annotation_row = row_anno,
  annotation_colors = anno_colors,
  show_rownames = FALSE,
  show_colnames = TRUE,
  border_color = NA,
  color = colorRampPalette(
    rev(
      brewer.pal(
        9,
        "RdBu"
      )
    )
  )(255),
  breaks = seq(
    -2.5,
    2.5,
    length.out = 256
  ),
  fontsize = 9,
  fontsize_col = 10,
  angle_col = 0
)

dev.off()

message("Tested loops: ", nrow(dt))
message("FDR < 0.05, no distance filter: ", sum(keep))
message("Heatmap rows after finite-variance filter: ", nrow(z))
message("Loss: ", loss_n)
message("Gain: ", gain_n)

message("")
message("Class composition:")
print(
  class_composition[
    order(
      Direction,
      -Percent
    )
  ]
)

message("")
message(
  "Overall Loss vs Gain class-composition Fisher P: ",
  signif(
    overall_test$p.value,
    4
  )
)

message("")
message("Per-class statistics:")
print(
  class_stats[
    order(FDR)
  ]
)

message("Figure: ", outfile)
