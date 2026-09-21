#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(depmap)
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

outdir <- "output/supplemental_figure10"
srcdir <- file.path(outdir, "source_data")
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

crispr <- as.data.table(depmap_crispr())
meta <- as.data.table(depmap_metadata())

cat("depmap package:", as.character(packageVersion("depmap")), "\n")
cat("CRISPR rows:", nrow(crispr), "\n")
cat("Metadata rows:", nrow(meta), "\n")

stopifnot(all(c(
  "depmap_id",
  "gene_name",
  "dependency"
) %in% names(crispr)))

stopifnot(all(c(
  "depmap_id",
  "lineage",
  "lineage_subtype"
) %in% names(meta)))

erg <- crispr[
  gene_name == "ERG",
  .(
    depmap_id,
    cell_line,
    ERG_dependency = dependency
  )
]

dat <- merge(
  erg,
  meta[
    ,
    .(
      depmap_id,
      lineage,
      lineage_subtype,
      primary_disease,
      subtype_disease
    )
  ],
  by = "depmap_id",
  all.x = TRUE
)

dat <- dat[
  is.finite(ERG_dependency) &
  !is.na(lineage)
]

lineage_summary <- dat[
  ,
  .(
    n = .N,
    median = median(ERG_dependency),
    q1 = quantile(ERG_dependency, 0.25),
    q3 = quantile(ERG_dependency, 0.75)
  ),
  by = lineage
][order(-median)]

dat[
  ,
  lineage := factor(
    lineage,
    levels = lineage_summary$lineage
  )
]



lymph_dat <- copy(dat)

lymph_dat[
  ,
  lymphoid_group := fcase(
    subtype_disease == "Acute Lymphoblastic Leukemia (ALL), B-cell",
    "B-cell acute lymphoblastic leukemia",

    subtype_disease == "Acute Lymphoblastic Leukemia (ALL), T-cell",
    "T-cell acute lymphoblastic leukemia",

    grepl("Diffuse Large B-Cell Lymphoma", subtype_disease, ignore.case = TRUE),
    "Diffuse large B-cell lymphoma",

    grepl("Burkitt", subtype_disease, ignore.case = TRUE),
    "Burkitt lymphoma",

    grepl("Mantle Cell", subtype_disease, ignore.case = TRUE),
    "Mantle cell lymphoma",

    grepl("Hodgkin", subtype_disease, ignore.case = TRUE),
    "Hodgkin lymphoma",

    grepl("Multiple Myeloma|Myeloma", subtype_disease, ignore.case = TRUE),
    "Plasma cell myeloma",

    grepl("T-cell", subtype_disease, ignore.case = TRUE) &
      primary_disease == "Lymphoma",
    "Mature T-cell lymphoma",

    grepl("B-cell", subtype_disease, ignore.case = TRUE) &
      primary_disease == "Lymphoma",
    "Other B-cell lymphoma",

    lineage == "lymphocyte" &
      grepl("non_hodgkin", lineage_subtype, ignore.case = TRUE),
    "Non-Hodgkin lymphoma",

    default = NA_character_
  )
]

lymph_dat <- lymph_dat[
  !is.na(lymphoid_group)
]

lymph_summary <- lymph_dat[
  ,
  .(
    n = .N,
    mean = mean(ERG_dependency, na.rm = TRUE),
    median = median(ERG_dependency, na.rm = TRUE),
    q1 = quantile(ERG_dependency, 0.25, na.rm = TRUE),
    q3 = quantile(ERG_dependency, 0.75, na.rm = TRUE)
  ),
  by = lymphoid_group
][order(median)]

lymph_dat[
  ,
  lymphoid_group := factor(
    lymphoid_group,
    levels = lymph_summary$lymphoid_group
  )
]


dat[
  ,
  model_highlight := ifelse(
    subtype_disease ==
      "Acute Lymphoblastic Leukemia (ALL), B-cell",
    "B-ALL",
    "Other"
  )
]

lymph_dat[
  ,
  group_highlight := ifelse(
    as.character(lymphoid_group) ==
      "B-cell acute lymphoblastic leukemia",
    "B-ALL",
    "Other"
  )
]

p1 <- ggplot(
  dat,
  aes(
    x = ERG_dependency,
    y = lineage
  )
) +
  geom_vline(
    xintercept = -0.5,
    linetype = 2,
    linewidth = 0.4,
    color = "grey35"
  ) +
  geom_boxplot(
    width = 0.48,
    outlier.shape = NA,
    fill = "white",
    color = "grey30",
    linewidth = 0.30
  ) +
  geom_jitter(
    aes(color = model_highlight),
    height = 0.11,
    width = 0,
    size = 0.85,
    alpha = 0.65
  ) +
  scale_color_manual(
    values = c(
      "Other" = "grey60",
      "B-ALL" = "#B2182B"
    ),
    breaks = "B-ALL",
    labels = "B-ALL models",
    name = NULL
  ) +
  scale_y_discrete(
    labels = function(x) gsub("_", " ", x)
  ) +
  labs(
    x = "ERG dependency score (Chronos)",
    y = "Cancer lineage"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.35),
    axis.text.y = element_text(size = 9),
    legend.position = "top",
    legend.justification = "left"
  )

p2 <- ggplot(
  lymph_dat,
  aes(
    x = ERG_dependency,
    y = lymphoid_group
  )
) +
  geom_vline(
    xintercept = -0.5,
    linetype = 2,
    linewidth = 0.4,
    color = "grey35"
  ) +
  geom_boxplot(
    aes(fill = group_highlight),
    width = 0.48,
    outlier.shape = NA,
    color = "grey25",
    linewidth = 0.35
  ) +
  geom_jitter(
    aes(color = group_highlight),
    height = 0.11,
    width = 0,
    size = 1.15,
    alpha = 0.75
  ) +
  scale_fill_manual(
    values = c(
      "Other" = "white",
      "B-ALL" = "#F4A582"
    ),
    guide = "none"
  ) +
  scale_color_manual(
    values = c(
      "Other" = "grey45",
      "B-ALL" = "#B2182B"
    ),
    guide = "none"
  ) +
  labs(
    x = "ERG dependency score (Chronos)",
    y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.35),
    axis.text.y = element_text(size = 9.5)
  )

p <- p1 / p2 +
  plot_layout(
    heights = c(1.45, 1)
  )

fwrite(
  dat,
  file.path(
    srcdir,
    "FigureS10E_DepMap_ERG_dependency.tsv"
  ),
  sep = "\t"
)

fwrite(
  lineage_summary,
  file.path(
    srcdir,
    "FigureS10E_DepMap_ERG_dependency_lineage_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  lymph_summary,
  file.path(
    srcdir,
    "FigureS10E_DepMap_ERG_dependency_lymphoid_summary.tsv"
  ),
  sep = "\t"
)

ggsave(
  file.path(
    outdir,
    "FigureS10E_DepMap_ERG_dependency_lineages_slide.pdf"
  ),
  p1,
  width = 7,
  height = 7.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "FigureS10E_DepMap_ERG_dependency_lineages_slide.png"
  ),
  p1,
  width = 7,
  height = 7.5,
  dpi = 300
)

ggsave(
  file.path(
    outdir,
    "FigureS10E_DepMap_ERG_dependency.pdf"
  ),
  p,
  width = 7,
  height = 9.5,
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "FigureS10E_DepMap_ERG_dependency.png"
  ),
  p,
  width = 7,
  height = 9.5,
  dpi = 300
)

cat("ERG models:", nrow(dat), "\n")
cat("Selected lymphoid models:", nrow(lymph_dat), "\n")
cat(
  file.path(
    outdir,
    "FigureS10E_DepMap_ERG_dependency.pdf"
  ),
  "\n"
)
