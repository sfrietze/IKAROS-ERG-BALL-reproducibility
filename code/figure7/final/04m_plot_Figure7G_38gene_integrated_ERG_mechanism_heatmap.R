#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

## INPUTS

class_file <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_IK1_ERG_gene_classification.tsv.gz"
)

counts_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_DESeq2_normalized_counts.tsv.gz"
)

qc_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_rescue_sample_QC.tsv"
)

outdir <- "output/figure7/final"
srcdir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(srcdir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(class_file),
  file.exists(counts_file),
  file.exists(qc_file)
)

## CANONICAL 38 GENES
##
## Start with the same 120 used in canonical Fig 7E:
##   85 concordant down
##   35 concordant up
##
## Then retain genes significantly reversed by high-dose
## ERG restoration.

cls <- fread(class_file)

required <- c(
  "gene_name",
  "IK1_ERG_class",
  "IK1_log2FC",
  "ERG_log2FC",
  "rescue_high_log2FC",
  "rescue_high_expected"
)

stopifnot(all(required %in% names(cls)))

g38 <- cls[
  IK1_ERG_class %chin% c(
    "Concordant down",
    "Concordant up"
  ) &
  rescue_high_expected == TRUE
]

g38[
  ,
  direction := fifelse(
    IK1_ERG_class == "Concordant down",
    "Concordant down — reversed by ERG restoration",
    "Concordant up — reversed by ERG restoration"
  )
]

cat("\n===== CANONICAL 38-GENE SET =====\n")
print(g38[, .N, by = direction])
cat("Total:", nrow(g38), "\n")

stopifnot(
  nrow(g38) == 38L,
  g38[IK1_ERG_class == "Concordant down", .N] == 23L,
  g38[IK1_ERG_class == "Concordant up", .N] == 15L
)

## SAMPLE MAP

qc <- fread(qc_file)

condition_order_raw <- c(
  "control",
  "OHT_low",
  "OHT_high",
  "DOX",
  "DOX_OHT_low",
  "DOX_OHT_high"
)

condition_labels <- c(
  control = "Control",
  OHT_low = "OHT low",
  OHT_high = "OHT high",
  DOX = "DOX",
  DOX_OHT_low = "DOX + OHT low",
  DOX_OHT_high = "DOX + OHT high"
)

qc <- qc[
  condition %chin% condition_order_raw
]

stopifnot(
  all(condition_order_raw %in% qc$condition)
)

sample_cols <- qc$sample_id

cat("\n===== SAMPLE COUNTS BY CONDITION =====\n")
print(qc[, .N, by = condition])

## NORMALIZED COUNTS

cnt <- fread(counts_file)

stopifnot(
  "gene_name" %in% names(cnt),
  all(sample_cols %in% names(cnt))
)

cnt38 <- cnt[
  gene_name %chin% g38$gene_name
]

cat("\nGenes recovered from normalized counts:", nrow(cnt38), "/ 38\n")

missing_genes <- setdiff(
  g38$gene_name,
  cnt38$gene_name
)

if (length(missing_genes)) {
  stop(
    "Missing normalized counts for: ",
    paste(missing_genes, collapse = ", ")
  )
}

## LONG SAMPLE-LEVEL LOG2 NORMALIZED COUNTS

long <- melt(
  cnt38[
    ,
    c("gene_name", sample_cols),
    with = FALSE
  ],
  id.vars = "gene_name",
  variable.name = "sample_id",
  value.name = "normalized_count"
)

long[
  ,
  normalized_count := as.numeric(normalized_count)
]

long[
  ,
  log2_count := log2(normalized_count + 1)
]

long <- merge(
  long,
  qc[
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

stopifnot(!anyNA(long$condition))

## CONDITION MEANS

means <- long[
  ,
  .(
    mean_log2_count = mean(
      log2_count,
      na.rm = TRUE
    )
  ),
  by = .(
    gene_name,
    condition
  )
]

wide <- dcast(
  means,
  gene_name ~ condition,
  value.var = "mean_log2_count"
)

stopifnot(
  all(condition_order_raw %in% names(wide))
)

## ROW Z SCORE ACROSS THE SIX CONDITIONS

m <- as.matrix(
  wide[
    ,
    ..condition_order_raw
  ]
)

storage.mode(m) <- "numeric"

z <- t(
  apply(
    m,
    1,
    function(v) {
      s <- sd(v, na.rm = TRUE)

      if (!is.finite(s) || s == 0) {
        rep(0, length(v))
      } else {
        (v - mean(v, na.rm = TRUE)) / s
      }
    }
  )
)

colnames(z) <- unname(
  condition_labels[condition_order_raw]
)

rownames(z) <- wide$gene_name

## MERGE EFFECT SIZES

plot_dt <- merge(
  g38[
    ,
    .(
      gene_name,
      IK1_ERG_class,
      direction,
      IK1_log2FC,
      ERG_log2FC,
      rescue_high_log2FC
    )
  ],
  wide,
  by = "gene_name",
  all.x = TRUE,
  sort = FALSE
)

## ROW ORDER
##
## Down genes first, then up genes.
## Within block, strongest ERG CRISPRi effect first.

plot_dt[
  ,
  direction_order := fifelse(
    IK1_ERG_class == "Concordant down",
    1L,
    2L
  )
]

plot_dt[
  ,
  ERG_abs := abs(ERG_log2FC)
]

setorder(
  plot_dt,
  direction_order,
  -ERG_abs
)

gene_order <- plot_dt$gene_name

## LEFT: IK1 + ERG CRISPRi EFFECTS

effect_dt <- rbindlist(
  list(
    plot_dt[
      ,
      .(
        gene_name,
        perturbation = "IK1",
        value = IK1_log2FC
      )
    ],
    plot_dt[
      ,
      .(
        gene_name,
        perturbation = "ERG CRISPRi",
        value = ERG_log2FC
      )
    ]
  )
)

effect_dt[
  ,
  gene_name := factor(
    gene_name,
    levels = rev(gene_order)
  )
]

effect_dt[
  ,
  perturbation := factor(
    perturbation,
    levels = c(
      "IK1",
      "ERG CRISPRi"
    )
  )
]

## RIGHT: SIX EXPRESSION STATES

z <- z[
  gene_order,
  ,
  drop = FALSE
]

expr_dt <- as.data.table(
  as.table(z)
)

setnames(
  expr_dt,
  c(
    "gene_name",
    "condition",
    "z"
  )
)

expr_dt[
  ,
  gene_name := factor(
    gene_name,
    levels = rev(gene_order)
  )
]

expr_dt[
  ,
  condition := factor(
    condition,
    levels = unname(
      condition_labels[condition_order_raw]
    )
  )
]

## BLOCK BOUNDARY

n_down <- plot_dt[
  IK1_ERG_class == "Concordant down",
  .N
]

## y positions are reversed because factor levels are reversed.
boundary_y <- 15.5

## PLOTS

p_effect <- ggplot(
  effect_dt,
  aes(
    x = perturbation,
    y = gene_name,
    fill = value
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.25
  ) +
  geom_hline(
    yintercept = boundary_y,
    linewidth = 0.7
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#E34A3A",
    midpoint = 0,
    limits = c(-5, 5),
    oob = scales::squish,
    name = "log2FC"
  ) +
  scale_x_discrete(
    expand = c(0, 0)
  ) +
  scale_y_discrete(
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_text(
      size = 7.5
    ),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(
      fill = NA,
      linewidth = 0.8
    ),
    legend.position = "bottom",
    plot.margin = margin(5, 3, 5, 5)
  )

p_expr <- ggplot(
  expr_dt,
  aes(
    x = condition,
    y = gene_name,
    fill = z
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.25
  ) +
  geom_hline(
    yintercept = boundary_y,
    linewidth = 0.7
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#E34A3A",
    midpoint = 0,
    limits = c(-2.5, 2.5),
    oob = scales::squish,
    name = "Row z-score"
  ) +
  scale_x_discrete(
    expand = c(0, 0)
  ) +
  scale_y_discrete(
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(
      fill = NA,
      linewidth = 0.8
    ),
    legend.position = "bottom",
    plot.margin = margin(5, 5, 5, 3)
  )

p <- p_effect + p_expr +
  plot_layout(
    widths = c(2.1, 6)
  )

## WRITE SOURCE DATA

z_out <- data.table(
  gene_name = gene_order,
  z
)

source_dt <- merge(
  plot_dt[
    ,
    .(
      gene_name,
      IK1_ERG_class,
      direction,
      IK1_log2FC,
      ERG_CRISPRi_log2FC = ERG_log2FC,
      ERG_restoration_high_log2FC = rescue_high_log2FC
    )
  ],
  z_out,
  by = "gene_name",
  all.x = TRUE,
  sort = FALSE
)

fwrite(
  source_dt,
  file.path(
    srcdir,
    "Figure7G_38gene_integrated_ERG_mechanism_heatmap.tsv"
  ),
  sep = "\t"
)

## SAVE

pdf_file <- file.path(
  outdir,
  "Figure7G_38gene_integrated_ERG_mechanism_heatmap.pdf"
)

png_file <- file.path(
  outdir,
  "Figure7G_38gene_integrated_ERG_mechanism_heatmap.png"
)

ggsave(
  pdf_file,
  p,
  width = 8.2,
  height = 8.0,
  device = cairo_pdf
)

ggsave(
  png_file,
  p,
  width = 8.2,
  height = 8.0,
  dpi = 300
)

cat("\n===== FINAL =====\n")
cat("Concordant down, reversed:", 23, "\n")
cat("Concordant up, reversed:  ", 15, "\n")
cat("Total:                    ", 38, "\n\n")
cat(pdf_file, "\n")
cat(png_file, "\n")
