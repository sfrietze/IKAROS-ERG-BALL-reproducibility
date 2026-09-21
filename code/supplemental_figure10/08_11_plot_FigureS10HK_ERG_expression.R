#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

crispri_file <- paste0(
  "output/figure8/source_data/",
  "Figure7_ERG_CRISPRi_ERG_expression_all_samples.tsv"
)

rescue_file <- paste0(
  "data/figure8/D2MR73_ERG_rescue/",
  "D2MR73-expression-matrix.tsv"
)

rescue_qc_file <- paste0(
  "data/figure8/D2MR73_ERG_rescue/",
  "D2MR73_metadata.tsv"
)

outdir <- "output/supplemental_figure10"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(crispri_file),
  file.exists(rescue_file),
  file.exists(rescue_qc_file)
)

c <- fread(crispri_file)

required_c <- c(
  "sample_id",
  "ERG_CPM",
  "cell_line",
  "guide",
  "replicate",
  "primary_analysis"
)

stopifnot(all(required_c %in% names(c)))

cdt <- c[
  primary_analysis == "yes" &
    cell_line == "PDX2",
  .(
    sample_id,
    guide,
    replicate,
    ERG_CPM
  )
]

cdt[
  ,
  group := fcase(
    guide %chin% c("NT1", "NT2"),
    "NT",

    guide %chin% c("ERG_g1", "ERG_g2"),
    "ERG CRISPRi",

    default = NA_character_
  )
]

cdt[
  ,
  group := factor(
    group,
    levels = c(
      "NT",
      "ERG CRISPRi"
    )
  )
]

stopifnot(
  nrow(cdt) == 8L,
  !anyNA(cdt$group)
)

cat("\n===== CRISPRI SAMPLES USED =====\n")
print(cdt)

crispri_summary <- cdt[
  ,
  .(
    mean = mean(ERG_CPM),
    n = .N
  ),
  by = group
]

cat("\n===== CRISPRI SUMMARY =====\n")
print(crispri_summary)

r <- fread(rescue_file)
q <- fread(rescue_qc_file)

stopifnot(
  "gene_name" %in% names(r),
  all(c(
    "sample_id",
    "replicate",
    "condition"
  ) %in% names(q))
)

erg_r <- r[
  gene_name == "ERG"
]

stopifnot(nrow(erg_r) == 1L)

cpm_cols <- grep(
  "_cpm$",
  names(r),
  value = TRUE
)

stopifnot(length(cpm_cols) == 18L)

rdt <- melt(
  erg_r[
    ,
    c("gene_name", cpm_cols),
    with = FALSE
  ],
  id.vars = "gene_name",
  variable.name = "cpm_column",
  value.name = "ERG_CPM"
)

rdt[
  ,
  sample_id := sub(
    "_cpm$",
    "",
    cpm_column
  )
]

rdt[
  ,
  ERG_CPM := as.numeric(ERG_CPM)
]

rdt <- merge(
  rdt,
  q[
    ,
    .(
      sample_id,
      replicate,
      condition
    )
  ],
  by = "sample_id",
  all.x = TRUE
)

stopifnot(!anyNA(rdt$condition))

rdt[
  ,
  condition_label := fcase(
    condition == "control",
    "Control",

    condition == "OHT_low",
    "OHT low",

    condition == "OHT_high",
    "OHT high",

    condition == "DOX",
    "DOX",

    condition == "DOX_OHT_low",
    "DOX + OHT low",

    condition == "DOX_OHT_high",
    "DOX + OHT high",

    default = NA_character_
  )
]

stopifnot(!anyNA(rdt$condition_label))

rescue_levels <- c(
  "Control",
  "OHT low",
  "OHT high",
  "DOX",
  "DOX + OHT low",
  "DOX + OHT high"
)

rdt[
  ,
  condition_label := factor(
    condition_label,
    levels = rescue_levels
  )
]

rescue_summary <- rdt[
  ,
  .(
    mean = mean(
      ERG_CPM,
      na.rm = TRUE
    ),
    sem = sd(
      ERG_CPM,
      na.rm = TRUE
    ) / sqrt(.N),
    n = .N
  ),
  by = condition_label
]

cat("\n===== ERG-ERT2 CPM SUMMARY =====\n")
print(rescue_summary)

p_crispri <- ggplot(
  cdt,
  aes(
    x = group,
    y = ERG_CPM
  )
) +
  geom_col(
    data = crispri_summary,
    aes(
      x = group,
      y = mean
    ),
    inherit.aes = FALSE,
    width = 0.7,
    fill = "grey82",
    color = "black",
    linewidth = 0.6
  ) +
  geom_point(
    size = 2.8,
    position = position_jitter(
      width = 0.07,
      height = 0
    )
  ) +
  labs(
    x = NULL,
    y = "ERG expression (CPM)",
    title = "ERG CRISPRi"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

p_rescue <- ggplot(
  rdt,
  aes(
    x = condition_label,
    y = ERG_CPM
  )
) +
  geom_col(
    data = rescue_summary,
    aes(
      x = condition_label,
      y = mean
    ),
    inherit.aes = FALSE,
    width = 0.7,
    fill = "grey82",
    color = "black",
    linewidth = 0.6
  ) +
  geom_errorbar(
    data = rescue_summary,
    aes(
      x = condition_label,
      ymin = mean - sem,
      ymax = mean + sem
    ),
    inherit.aes = FALSE,
    width = 0.15,
    linewidth = 0.7
  ) +
  geom_point(
    size = 2.6,
    position = position_jitter(
      width = 0.06,
      height = 0
    )
  ) +
  labs(
    x = NULL,
    y = "ERG expression (CPM)",
    title = "ERG-ERT2 experiment"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

p <- p_crispri + p_rescue +
  plot_layout(
    widths = c(1, 1.45)
  )

fwrite(
  cdt,
  file.path(
    srcdir,
    "FigureS10H_ERG_CRISPRi_ERG_expression_samples.tsv"
  ),
  sep = "\t"
)

fwrite(
  crispri_summary,
  file.path(
    srcdir,
    "FigureS10H_ERG_CRISPRi_ERG_expression_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  rdt,
  file.path(
    srcdir,
    "FigureS10K_ERG_ERT2_ERG_CPM_samples.tsv"
  ),
  sep = "\t"
)

fwrite(
  rescue_summary,
  file.path(
    srcdir,
    "FigureS10K_ERG_ERT2_ERG_CPM_summary.tsv"
  ),
  sep = "\t"
)

pdf_file <- file.path(
  outdir,
  "FigureS10HK_ERG_expression_CRISPRi_and_ERT2.pdf"
)

png_file <- file.path(
  outdir,
  "FigureS10HK_ERG_expression_CRISPRi_and_ERT2.png"
)

ggsave(
  pdf_file,
  p,
  width = 9.5,
  height = 4.8,
  device = cairo_pdf
)

ggsave(
  png_file,
  p,
  width = 9.5,
  height = 4.8,
  dpi = 300
)

cat("\n===== WRITTEN =====\n")
cat(pdf_file, "\n")
cat(png_file, "\n")
