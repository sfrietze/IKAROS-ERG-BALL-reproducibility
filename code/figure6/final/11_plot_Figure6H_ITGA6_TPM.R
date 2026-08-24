#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ============================================================
# Inputs
# ============================================================

tpm_file <- "data/rna/induction_TPM.tsv.gz"
meta_file <- "data/rna/sample_metadata.tsv"

outdir <- "output/figure6/final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(tpm_file),
  file.exists(meta_file)
)

tpm <- fread(tpm_file)
meta <- fread(meta_file)

cat("\n===== TPM COLUMNS =====\n")
print(names(tpm))

cat("\n===== METADATA =====\n")
print(meta)

stopifnot(
  all(c(
    "GeneID",
    "Gene"
  ) %in% names(tpm)),
  all(c(
    "sample",
    "cell_line",
    "condition",
    "replicate"
  ) %in% names(meta))
)

# ============================================================
# Restrict to MXP5 / PDX2 and CON / IK1
# ============================================================

meta2 <- meta[
  cell_line %chin% c(
    "MXP5",
    "PDX2"
  ) &
  condition %chin% c(
    "CON",
    "IK1"
  )
]

meta2[
  ,
  cell_line := factor(
    cell_line,
    levels = c(
      "MXP5",
      "PDX2"
    )
  )
]

meta2[
  ,
  condition := factor(
    condition,
    levels = c(
      "CON",
      "IK1"
    )
  )
]

sample_cols <- intersect(
  meta2$sample,
  names(tpm)
)

cat("\n===== SAMPLES USED =====\n")
print(
  meta2[
    sample %chin% sample_cols
  ][order(cell_line, condition, replicate)]
)

stopifnot(
  length(sample_cols) > 0
)

# ============================================================
# Helper: extract one gene into long format
# ============================================================

extract_gene <- function(gene) {

  x <- tpm[
    Gene == gene
  ]

  if (!nrow(x)) {
    stop(
      "Gene not found in TPM matrix: ",
      gene
    )
  }

  # If there are duplicate rows for a gene symbol, keep all
  # rows initially and sum TPM by sample.
  xlong <- melt(
    x,
    id.vars = c(
      "GeneID",
      "Gene",
      "gene_length_bp"
    ),
    measure.vars = sample_cols,
    variable.name = "sample",
    value.name = "TPM"
  )

  d <- xlong[
    ,
    .(
      TPM = sum(
        TPM,
        na.rm = TRUE
      )
    ),
    by = .(
      Gene,
      sample
    )
  ]

  d <- merge(
    d,
    meta2[
      ,
      .(
        sample,
        cell_line,
        condition,
        replicate
      )
    ],
    by = "sample",
    all.x = TRUE
  )

  d[
    order(
      cell_line,
      condition,
      replicate
    )
  ]
}

# ============================================================
# Helper: plotting
# ============================================================

plot_gene <- function(
  gene,
  title_text,
  outfile_stub
) {

  d <- extract_gene(gene)

  cat(
    "\n===== ",
    gene,
    " TPM =====\n",
    sep = ""
  )

  print(d)

  sm <- d[
    ,
    .(
      N = .N,
      mean_TPM = mean(
        TPM,
        na.rm = TRUE
      ),
      sem_TPM = sd(
        TPM,
        na.rm = TRUE
      ) / sqrt(.N)
    ),
    by = .(
      cell_line,
      condition
    )
  ]

  cat(
    "\n===== ",
    gene,
    " SUMMARY =====\n",
    sep = ""
  )

  print(sm)

  p <- ggplot(
    sm,
    aes(
      x = condition,
      y = mean_TPM,
      fill = condition
    )
  ) +

    geom_col(
      width = 0.68
    ) +

    geom_errorbar(
      aes(
        ymin = pmax(
          0,
          mean_TPM - sem_TPM
        ),
        ymax = mean_TPM + sem_TPM
      ),
      width = 0.12,
      linewidth = 0.65
    ) +

    geom_point(
      data = d,
      aes(
        x = condition,
        y = TPM,
        fill = condition
      ),
      inherit.aes = FALSE,
      position = position_jitter(
        width = 0.06,
        height = 0,
        seed = 1
      ),
      shape = 21,
      size = 2.5,
      stroke = 0.5,
      colour = "black",
      fill = "black"
    ) +

    facet_wrap(
      ~cell_line,
      nrow = 1,
      scales = "free_y"
    ) +

    scale_fill_manual(
      values = c(
        "CON" = "#9ED9E8",
        "IK1" = "#283593"
      ),
      breaks = c(
        "CON",
        "IK1"
      )
    ) +

    scale_y_continuous(
      expand = expansion(
        mult = c(
          0,
          0.08
        )
      )
    ) +

    labs(
      title = title_text,
      x = NULL,
      y = "TPM",
      fill = NULL
    ) +

    theme_classic(
      base_size = 11
    ) +

    theme(
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.7
      ),
      axis.line = element_blank(),
      axis.text = element_text(
        colour = "black"
      ),
      axis.text.x = element_text(
        size = 10
      ),
      axis.title = element_text(
        colour = "black"
      ),
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold",
        size = 10
      ),
      plot.title = element_text(
        face = "italic",
        size = 13
      ),
      legend.position = "none",
      plot.margin = margin(
        5,
        5,
        5,
        5
      )
    )

  ggsave(
    file.path(
      outdir,
      paste0(
        outfile_stub,
        ".pdf"
      )
    ),
    p,
    width = 4.6,
    height = 3.2,
    device = cairo_pdf
  )

  ggsave(
    file.path(
      outdir,
      paste0(
        outfile_stub,
        ".png"
      )
    ),
    p,
    width = 4.6,
    height = 3.2,
    dpi = 400,
    bg = "white"
  )

  srcdir <- file.path(outdir, "source_data")
  dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

  fwrite(
    d,
    file.path(
      srcdir,
      paste0(
        outfile_stub,
        "_source_data.tsv"
      )
    ),
    sep = "\t"
  )

  invisible(
    list(
      plot = p,
      data = d,
      summary = sm
    )
  )
}

# ============================================================
# ITGA6
# ============================================================

itga6 <- plot_gene(
  gene = "ITGA6",
  title_text = "ITGA6",
  outfile_stub =
    "Figure6H_ITGA6_MXP5_PDX2_TPM"
)

cat(
  "\n11 TPM plotting complete.\n"
)
