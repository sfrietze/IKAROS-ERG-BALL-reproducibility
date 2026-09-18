library(GEOquery)
library(tidyverse)

figure_dir <- "output/supplemental_figure2"
source_dir <- file.path(figure_dir, "source_data")

dir.create(
  source_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

gse <- getGEO(
  "GSE11877",
  GSEMatrix = TRUE,
  AnnotGPL = TRUE
)[[1]]

expr <- log2(exprs(gse) + 1)
pd <- pData(gse)
fd <- fData(gse)

symbol_col <- grep(
  "gene.?symbol|symbol",
  colnames(fd),
  value = TRUE,
  ignore.case = TRUE
)[1]

if (is.na(symbol_col)) {
  stop("Could not identify the GPL570 gene-symbol column.")
}

erg_probe_ids <- rownames(fd)[
  str_detect(
    as.character(fd[[symbol_col]]),
    regex("\\bERG\\b")
  )
]

if (length(erg_probe_ids) == 0) {
  stop("No ERG probes were identified on GPL570.")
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
    "FigureS2H_GSE11877_ERG_probes.tsv"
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

metadata_cols <- grep(
  "title|source_name|characteristics",
  colnames(pd),
  value = TRUE,
  ignore.case = TRUE
)

sample_annotation <- apply(
  pd[
    ,
    metadata_cols,
    drop = FALSE
  ],
  1,
  paste,
  collapse = " | "
)

bcr_col <- colnames(pd)[
  map_lgl(
    pd,
    function(x) {
      any(
        str_detect(
          as.character(x),
          regex(
            "^BCR.?ABL",
            ignore_case = TRUE
          )
        ),
        na.rm = TRUE
      )
    }
  )
]

if (length(bcr_col) != 1) {
  stop("Could not uniquely identify the BCR-ABL metadata column.")
}

bcr_status <- as.character(
  pd[[bcr_col]]
)

plot_dt <- tibble(
  geo_accession = rownames(pd),
  sample_name = as.character(pd$title),
  annotation = sample_annotation,
  bcr_abl_status = bcr_status,
  erg_expression = erg_expression[rownames(pd)]
) %>%
  mutate(
    subtype = case_when(
      str_detect(
        bcr_abl_status,
        regex(
          "Positive",
          ignore_case = TRUE
        )
      ) ~ "BCR::ABL1",

      str_detect(
        annotation,
        regex(
          "E2A-PBX[^|]*:\\s*Positive",
          ignore_case = TRUE
        )
      ) ~ "TCF3::PBX1",

      str_detect(
        annotation,
        regex(
          "MLL\\s*:\\s*Positive",
          ignore_case = TRUE
        )
      ) ~ "KMT2A-r",

      str_detect(
        annotation,
        regex(
          "TEL-AML[^|]*:\\s*Positive",
          ignore_case = TRUE
        )
      ) ~ "ETV6::RUNX1",

      str_detect(
        annotation,
        regex(
          "trisomy 4 and 10\\s*:\\s*Positive",
          ignore_case = TRUE
        )
      ) ~ "Trisomy 4/10",

      TRUE ~ "Other"
    ),
    subtype = factor(
      subtype,
      levels = c(
        "BCR::ABL1",
        "TCF3::PBX1",
        "KMT2A-r",
        "ETV6::RUNX1",
        "Trisomy 4/10",
        "Other"
      )
    )
  )

if (nrow(plot_dt) != 207) {
  stop("Expected 207 samples in GSE11877.")
}

write_tsv(
  plot_dt,
  file.path(
    source_dir,
    "FigureS2H_GSE11877_ERG_expression.tsv"
  )
)

comparison_groups <- levels(plot_dt$subtype)[-1]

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
    "FigureS2H_GSE11877_ERG_statistics.tsv"
  )
)

subtype_counts <- plot_dt %>%
  count(
    subtype,
    name = "n"
  )

axis_labels <- subtype_counts %>%
  mutate(
    label = case_when(
      subtype == "BCR::ABL1" ~ paste0(
        "BCR::ABL1\n(Ph+)\nn=", n
      ),
      subtype == "TCF3::PBX1" ~ paste0(
        "TCF3::PBX1\nn=", n
      ),
      subtype == "KMT2A-r" ~ paste0(
        "KMT2A-r\nn=", n
      ),
      subtype == "ETV6::RUNX1" ~ paste0(
        "ETV6::RUNX1\nn=", n
      ),
      subtype == "Trisomy 4/10" ~ paste0(
        "Trisomy\n4/10\nn=", n
      ),
      subtype == "Other" ~ paste0(
        "Other\nn=", n
      )
    )
  ) %>%
  select(
    subtype,
    label
  ) %>%
  deframe()

data_max <- max(
  plot_dt$erg_expression,
  na.rm = TRUE
)

data_min <- min(
  plot_dt$erg_expression,
  na.rm = TRUE
)

data_range <- data_max - data_min
stats_y <- data_max + 0.06 * data_range
header_y <- data_max + 0.23 * data_range
upper_limit <- data_max + 0.32 * data_range
lower_limit <- floor(data_min)

subtype_colors <- c(
  "BCR::ABL1" = "#8FD3E3",
  "TCF3::PBX1" = "#777777",
  "KMT2A-r" = "#777777",
  "ETV6::RUNX1" = "#777777",
  "Trisomy 4/10" = "#777777",
  "Other" = "#777777"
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
    size = 0.75,
    alpha = 0.75
  ) +
  geom_text(
    data = stats_dt,
    aes(
      x = x,
      y = stats_y,
      label = fdr_label
    ),
    inherit.aes = FALSE,
    color = "black",
    size = 1.9,
    angle = 45,
    hjust = 0
  ) +
  annotate(
    "text",
    x = 3.5,
    y = header_y,
    label = "FDR vs BCR::ABL1",
    size = 2.1
  ) +
  scale_color_manual(
    values = subtype_colors
  ) +
  scale_x_discrete(
    labels = axis_labels
  ) +
  scale_y_continuous(
    limits = c(
      lower_limit,
      upper_limit
    ),
    breaks = scales::breaks_pretty(n = 5),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = expression(
      italic(ERG) ~ "expression (log"[2] * ")"
    ),
    title = expression(italic(ERG)),
    subtitle = "COG P9906 high-risk pediatric B-ALL"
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
      size = 6.2,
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
    "FigureS2H_ERG_expression_GSE11877_subtypes.pdf"
  ),
  p,
  width = 3.65,
  height = 2.7,
  units = "in",
  device = cairo_pdf
)
