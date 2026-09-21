library(GEOquery)
library(tidyverse)

figure_dir <- "output/supplemental_figure3"
source_dir <- file.path(figure_dir, "source_data")

dir.create(
  source_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

gse <- getGEO(
  "GSE5314",
  GSEMatrix = TRUE,
  AnnotGPL = TRUE
)[[1]]

expr <- exprs(gse)
pd <- pData(gse)
fd <- fData(gse)

symbol_col <- grep(
  "gene.?symbol|symbol",
  colnames(fd),
  value = TRUE,
  ignore.case = TRUE
)[1]

if (!is.na(symbol_col)) {
  erg_probe_ids <- rownames(fd)[
    str_detect(
      as.character(fd[[symbol_col]]),
      regex("\\bERG\\b")
    )
  ]
} else {
  genbank_col <- grep(
    "^GenBank$|GB_ACC|accession",
    colnames(fd),
    value = TRUE,
    ignore.case = TRUE
  )[1]

  if (
    is.na(genbank_col) ||
    !requireNamespace("AnnotationDbi", quietly = TRUE) ||
    !requireNamespace("org.Hs.eg.db", quietly = TRUE)
  ) {
    stop(
      paste(
        "ERG probes could not be mapped.",
        "Install AnnotationDbi and org.Hs.eg.db."
      )
    )
  }

  accessions <- as.character(fd[[genbank_col]])
  accessions <- sub("\\.[0-9]+$", "", accessions)

  gene_symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = unique(accessions[!is.na(accessions)]),
    keytype = "ACCNUM",
    column = "SYMBOL",
    multiVals = "first"
  )

  probe_symbols <- unname(
    gene_symbols[accessions]
  )

  erg_probe_ids <- rownames(fd)[
    !is.na(probe_symbols) &
      probe_symbols == "ERG"
  ]
}

if (length(erg_probe_ids) == 0) {
  stop("No ERG probes were identified on GPL3999.")
}

erg_probe_dt <- rownames_to_column(
  as.data.frame(
    fd[
      erg_probe_ids,
      ,
      drop = FALSE
    ]
  ),
  "probe_id"
)

write_tsv(
  erg_probe_dt,
  file.path(
    source_dir,
    "FigureS3G_GSE5314_ERG_probes.tsv"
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

plot_dt <- tibble(
  geo_accession = rownames(pd),
  sample_name = as.character(pd$title),
  sample_number = readr::parse_number(
    as.character(pd$title)
  ),
  erg_expression = erg_expression[rownames(pd)]
) %>%
  mutate(
    ph_status = case_when(
      sample_number >= 1 &
        sample_number <= 37 ~ "Ph+",
      sample_number >= 38 &
        sample_number <= 54 ~ "Ph-",
      TRUE ~ NA_character_
    )
  )

if (
  anyNA(plot_dt$sample_number) ||
  !setequal(
    plot_dt$sample_number,
    1:54
  )
) {
  stop(
    "GSE5314 sample titles do not resolve uniquely to ALL1-ALL54."
  )
}

if (anyNA(plot_dt$ph_status)) {
  stop("One or more samples could not be assigned Ph status.")
}

plot_dt <- plot_dt %>%
  mutate(
    ph_status = factor(
      ph_status,
      levels = c("Ph+", "Ph-")
    )
  )


group_counts <- plot_dt %>%
  count(
    ph_status,
    name = "n"
  )

if (sum(group_counts$n) != 54) {
  stop("Expected 54 samples in GSE5314.")
}

write_tsv(
  plot_dt,
  file.path(
    source_dir,
    "FigureS3G_GSE5314_ERG_expression.tsv"
  )
)

test_result <- wilcox.test(
  erg_expression ~ ph_status,
  data = plot_dt,
  alternative = "two.sided",
  exact = FALSE
)

stats_dt <- tibble(
  comparison = "Ph+ vs Ph-",
  test = "Two-sided Wilcoxon rank-sum test",
  n_Ph_positive = sum(plot_dt$ph_status == "Ph+"),
  n_Ph_negative = sum(plot_dt$ph_status == "Ph-"),
  p_value = test_result$p.value
)

write_tsv(
  stats_dt,
  file.path(
    source_dir,
    "FigureS3G_GSE5314_ERG_statistics.tsv"
  )
)

p_label <- if (test_result$p.value < 0.001) {
  "P < 0.001"
} else {
  paste0(
    "P = ",
    formatC(
      test_result$p.value,
      format = "f",
      digits = 3
    )
  )
}

axis_labels <- group_counts %>%
  mutate(
    label = paste0(
      ph_status,
      "\nn = ",
      n
    )
  ) %>%
  select(
    ph_status,
    label
  ) %>%
  deframe()

data_min <- min(
  plot_dt$erg_expression,
  na.rm = TRUE
)

data_max <- max(
  plot_dt$erg_expression,
  na.rm = TRUE
)

data_range <- data_max - data_min
bracket_y <- data_max + 0.08 * data_range
label_y <- data_max + 0.15 * data_range
upper_limit <- data_max + 0.25 * data_range
lower_limit <- floor(data_min)

p <- ggplot(
  plot_dt,
  aes(
    x = ph_status,
    y = erg_expression,
    color = ph_status
  )
) +
  geom_boxplot(
    width = 0.58,
    linewidth = 0.5,
    outlier.shape = NA,
    fill = "white"
  ) +
  geom_point(
    position = position_jitter(
      width = 0.12,
      height = 0,
      seed = 12
    ),
    shape = 16,
    size = 0.9,
    alpha = 0.8
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 2,
    y = bracket_y,
    yend = bracket_y,
    linewidth = 0.4
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 1,
    y = bracket_y,
    yend = bracket_y - 0.04 * data_range,
    linewidth = 0.4
  ) +
  annotate(
    "segment",
    x = 2,
    xend = 2,
    y = bracket_y,
    yend = bracket_y - 0.04 * data_range,
    linewidth = 0.4
  ) +
  annotate(
    "text",
    x = 1.5,
    y = label_y,
    label = p_label,
    size = 2.4
  ) +
  scale_color_manual(
    values = c(
      "Ph+" = "#8FD3E3",
      "Ph-" = "#777777"
    )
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
      size = 7,
      color = "black"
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
    "FigureS3G_ERG_expression_GSE5314.pdf"
  ),
  p,
  width = 1.9,
  height = 2.2,
  units = "in",
  device = cairo_pdf
)
