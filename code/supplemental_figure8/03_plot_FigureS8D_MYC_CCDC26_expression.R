#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

project_dir <- normalizePath(".", mustWork = TRUE)

data_dir <- file.path(
  project_dir,
  "data",
  "figure7",
  "expression"
)

outdir <- file.path(
  project_dir,
  "output",
  "supplemental_figure8"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  source_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

counts <- fread(
  file.path(
    data_dir,
    "Figure7F_MXP5_PDX2_24h_counts.tsv"
  )
)

lengths <- fread(
  file.path(
    data_dir,
    "gencode.v36_gene_lengths.tsv.gz"
  )
)

setnames(
  counts,
  names(counts)[1],
  "GeneID"
)

setnames(
  counts,
  names(counts)[2:9],
  c(
    "MXP5_CON_rep1",
    "MXP5_CON_rep2",
    "MXP5_IK1_rep1",
    "MXP5_IK1_rep2",
    "PDX2_CON_rep1",
    "PDX2_CON_rep2",
    "PDX2_IK1_rep1",
    "PDX2_IK1_rep2"
  )
)

counts[
  ,
  GeneID := sub(
    "\\..*$",
    "",
    GeneID
  )
]

x <- merge(
  counts,
  lengths,
  by = "GeneID"
)

sample_cols <- setdiff(
  names(counts),
  "GeneID"
)

for (s in sample_cols) {
  x[
    ,
    (s) := get(s) / gene_length_bp
  ]
}

for (s in sample_cols) {
  denom <- sum(
    x[[s]],
    na.rm = TRUE
  )

  x[
    ,
    (s) := get(s) / denom * 1e6
  ]
}

genes <- data.table(
  GeneID = c(
    "ENSG00000136997",
    "ENSG00000172244"
  ),
  Gene = c(
    "MYC",
    "CCDC26"
  )
)

plot_data <- merge(
  genes,
  x[
    ,
    c(
      "GeneID",
      sample_cols
    ),
    with = FALSE
  ],
  by = "GeneID"
)

plot_data <- melt(
  plot_data,
  id.vars = c(
    "GeneID",
    "Gene"
  ),
  variable.name = "sample",
  value.name = "TPM"
)

plot_data[
  ,
  cell_line := fifelse(
    grepl("^MXP5", sample),
    "MXP5",
    "PDX2"
  )
]

plot_data[
  ,
  condition := fifelse(
    grepl("_CON_", sample),
    "CON",
    "IK1"
  )
]

plot_data[
  ,
  condition := factor(
    condition,
    levels = c(
      "CON",
      "IK1"
    )
  )
]

summary_data <- plot_data[
  ,
  .(
    mean_TPM = mean(
      TPM,
      na.rm = TRUE
    ),
    SEM = sd(
      TPM,
      na.rm = TRUE
    ) / sqrt(.N),
    n = .N
  ),
  by = .(
    Gene,
    condition
  )
]

fwrite(
  plot_data,
  file.path(
    source_dir,
    "FigureS8D_MYC_CCDC26_expression.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_data,
  file.path(
    source_dir,
    "FigureS8D_MYC_CCDC26_expression_summary.tsv"
  ),
  sep = "\t"
)

make_plot <- function(gene_name) {

  pd <- plot_data[
    Gene == gene_name
  ]

  sd <- summary_data[
    Gene == gene_name
  ]

  ggplot() +
    geom_col(
      data = sd,
      aes(
        x = condition,
        y = mean_TPM,
        fill = condition
      ),
      color = "black",
      width = 0.6
    ) +
    geom_errorbar(
      data = sd,
      aes(
        x = condition,
        ymin = mean_TPM - SEM,
        ymax = mean_TPM + SEM
      ),
      width = 0.25,
      linewidth = 0.6,
      color = "black"
    ) +
    geom_point(
      data = pd,
      aes(
        x = condition,
        y = TPM,
        color = cell_line
      ),
      size = 2,
      position = position_jitter(
        width = 0.05,
        height = 0,
        seed = 1
      )
    ) +
    scale_fill_manual(
      values = c(
        CON = "#add8e6",
        IK1 = "#2b2b6a"
      )
    ) +
    scale_color_manual(
      values = c(
        MXP5 = "black",
        PDX2 = "gray50"
      )
    ) +
    labs(
      y = "TPM",
      x = NULL,
      title = gene_name
    ) +
    guides(
      fill = "none"
    ) +
    theme_classic(
      base_size = 11
    ) +
    theme(
      axis.line = element_line(
        color = "black",
        linewidth = 0.7
      ),
      axis.ticks = element_line(
        color = "black",
        linewidth = 0.6
      ),
      axis.ticks.length = unit(
        0.12,
        "cm"
      ),
      axis.text = element_text(
        color = "black",
        size = 9
      ),
      plot.title = element_text(
        face = "italic",
        hjust = 0.5,
        size = 12
      ),
      legend.title = element_blank(),
      legend.position = "bottom"
    )
}

p_myc <- make_plot(
  "MYC"
)

p_ccdc26 <- make_plot(
  "CCDC26"
)

p <- p_myc +
  p_ccdc26 +
  plot_layout(
    guides = "collect"
  )

ggsave(
  file.path(
    outdir,
    "FigureS8D_MYC_CCDC26_expression.pdf"
  ),
  p,
  width = 4.6,
  height = 4.0,
  device = cairo_pdf
)
