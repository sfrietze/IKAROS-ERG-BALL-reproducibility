library(GEOquery)
library(tidyverse)

figure_dir <- "output/supplemental_figure2"
source_dir <- file.path(figure_dir, "source_data")

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  source_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

gse <- getGEO(
  "GSE34861",
  GSEMatrix = TRUE,
  AnnotGPL = TRUE
)[[1]]

expr <- exprs(gse)
pd <- pData(gse)
fd <- fData(gse)

annotation_text <- apply(
  fd,
  1,
  paste,
  collapse = " | "
)

erg_probe_ids <- rownames(fd)[
  str_detect(
    annotation_text,
    regex("\\bERG\\b")
  )
]

if (length(erg_probe_ids) == 0) {
  stop("No ERG probes were identified.")
}

write_tsv(
  rownames_to_column(
    as.data.frame(
      fd[
        erg_probe_ids,
        ,
        drop = FALSE
      ]
    ),
    "probe_id"
  ),
  file.path(
    source_dir,
    "FigureS2H_GSE34861_ERG_probes.tsv"
  )
)

erg_expression <- colMeans(
  expr[
    erg_probe_ids,
    ,
    drop = FALSE
  ],
  na.rm = TRUE
)

pathology_col <- grep(
  "^pathology",
  colnames(pd),
  value = TRUE,
  ignore.case = TRUE
)[1]

cytogenetics_col <- grep(
  "^cytogenetics",
  colnames(pd),
  value = TRUE,
  ignore.case = TRUE
)[1]

if (is.na(pathology_col) || is.na(cytogenetics_col)) {
  stop("Could not identify pathology or cytogenetics metadata.")
}

plot_dt <- tibble(
  geo_accession = rownames(pd),
  sample_name = as.character(pd$title),
  pathology = as.character(pd[[pathology_col]]),
  cytogenetics = as.character(pd[[cytogenetics_col]]),
  erg_expression = erg_expression[rownames(pd)]
) %>%
  mutate(
    subtype = case_when(
      str_detect(
        pathology,
        regex(
          "normal.*pre.?B|pre.?B.*normal",
          ignore_case = TRUE
        )
      ) ~ "Normal pre-B",

      str_detect(
        cytogenetics,
        regex(
          "BCR.?ABL|t\\(9;?22\\)|Philadelphia",
          ignore_case = TRUE
        )
      ) ~ "BCR::ABL1",

      str_detect(
        cytogenetics,
        regex(
          "E2A.?PBX1|TCF3.?PBX1|t\\(1;?19\\)",
          ignore_case = TRUE
        )
      ) ~ "TCF3::PBX1",

      str_detect(
        cytogenetics,
        regex(
          "MLL|KMT2A|11q23|t\\(4;?11\\)",
          ignore_case = TRUE
        )
      ) ~ "KMT2A-r",

      TRUE ~ "Other B-ALL"
    ),
    subtype = factor(
      subtype,
      levels = c(
        "Normal pre-B",
        "BCR::ABL1",
        "TCF3::PBX1",
        "KMT2A-r",
        "Other B-ALL"
      )
    )
  )

write_tsv(
  plot_dt,
  file.path(
    source_dir,
    "FigureS2H_GSE34861_ERG_expression.tsv"
  )
)

comparison_groups <- c(
  "Normal pre-B",
  "TCF3::PBX1",
  "KMT2A-r",
  "Other B-ALL"
)

stats_dt <- map_dfr(
  comparison_groups,
  function(comparison_group) {
    reference_values <- plot_dt %>%
      filter(subtype == "BCR::ABL1") %>%
      pull(erg_expression)

    comparison_values <- plot_dt %>%
      filter(subtype == comparison_group) %>%
      pull(erg_expression)

    test_result <- wilcox.test(
      reference_values,
      comparison_values,
      alternative = "two.sided",
      exact = FALSE
    )

    tibble(
      reference = "BCR::ABL1",
      comparison = comparison_group,
      n_reference = length(reference_values),
      n_comparison = length(comparison_values),
      p_value = test_result$p.value
    )
  }
) %>%
  mutate(
    fdr_BH = p.adjust(
      p_value,
      method = "BH"
    ),
    fdr_label = case_when(
      fdr_BH < 0.001 ~ "FDR<0.001",
      TRUE ~ paste0(
        "FDR=",
        formatC(
          fdr_BH,
          format = "f",
          digits = 3
        )
      )
    ),
    x = match(
      comparison,
      levels(plot_dt$subtype)
    )
  )

write_tsv(
  stats_dt,
  file.path(
    source_dir,
    "FigureS2H_GSE34861_ERG_statistics.tsv"
  )
)

subtype_counts <- plot_dt %>%
  count(subtype, name = "n")

subtype_labels <- subtype_counts %>%
  mutate(
    label = case_when(
      subtype == "Normal pre-B" ~ paste0(
        "Normal\npre-B\nn=", n
      ),
      subtype == "BCR::ABL1" ~ paste0(
        "BCR::ABL1\n(Ph+)\nn=", n
      ),
      subtype == "TCF3::PBX1" ~ paste0(
        "TCF3::PBX1\nn=", n
      ),
      subtype == "KMT2A-r" ~ paste0(
        "KMT2A-r\nn=", n
      ),
      subtype == "Other B-ALL" ~ paste0(
        "Other\nB-ALL\nn=", n
      )
    )
  ) %>%
  select(subtype, label) %>%
  deframe()

subtype_colors <- c(
  "Normal pre-B" = "#777777",
  "BCR::ABL1" = "#8FD3E3",
  "TCF3::PBX1" = "#777777",
  "KMT2A-r" = "#777777",
  "Other B-ALL" = "#777777"
)

p <- ggplot(
  plot_dt,
  aes(
    x = subtype,
    y = erg_expression,
    color = subtype
  )
) +
  geom_boxplot(
    width = 0.55,
    linewidth = 0.5,
    outlier.shape = NA,
    fill = "white"
  ) +
  geom_point(
    position = position_jitter(
      width = 0.13,
      height = 0,
      seed = 12
    ),
    shape = 16,
    size = 0.8,
    alpha = 0.75
  ) +
  geom_text(
    data = stats_dt,
    aes(
      x = x,
      y = 14.55,
      label = fdr_label
    ),
    inherit.aes = FALSE,
    color = "black",
    size = 2
  ) +
  annotate(
    "text",
    x = 3,
    y = 14.82,
    label = "FDR vs BCR::ABL1",
    size = 2.1
  ) +
  scale_color_manual(
    values = subtype_colors
  ) +
  scale_x_discrete(
    labels = subtype_labels
  ) +
  scale_y_continuous(
    limits = c(6, 15),
    breaks = seq(6, 14, by = 2),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = expression(
      italic(ERG) ~ "expression (log"[2] * ")"
    ),
    title = expression(italic(ERG)),
    subtitle = "ECOG E2993 adult B-ALL"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.line = element_line(
      linewidth = 0.55,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.45,
      color = "black"
    ),
    axis.ticks.length = grid::unit(
      1.2,
      "mm"
    ),
    axis.text = element_text(
      size = 6.5,
      color = "black"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      lineheight = 0.9
    ),
    axis.title.y = element_text(
      size = 8,
      margin = margin(r = 3)
    ),
    plot.title = element_text(
      size = 9,
      hjust = 0.5,
      margin = margin(b = 0)
    ),
    plot.subtitle = element_text(
      size = 7,
      hjust = 0.5,
      margin = margin(b = 2)
    ),
    plot.margin = margin(
      t = 3,
      r = 3,
      b = 2,
      l = 3
    ),
    legend.position = "none"
  )

ggsave(
  file.path(
    figure_dir,
    "FigureS2H_ERG_expression_GSE34861.pdf"
  ),
  p,
  width = 3.35,
  height = 2.65,
  units = "in",
  device = cairo_pdf
)

