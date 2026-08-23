#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

dir.create("output/figure7/mechanism", recursive = TRUE, showWarnings = FALSE)

# Helpers

find_deg_file <- function(patterns, label) {

  roots <- c(
    "output/figure7/source_data",
    "output/figure7",
    "data/figure7"
  )

  ff <- unique(unlist(lapply(
    roots,
    function(x) {
      if (!dir.exists(x)) return(character())
      list.files(
        x,
        recursive = TRUE,
        full.names = TRUE,
        pattern = "\\.(tsv|txt|csv)(\\.gz)?$"
      )
    }
  )))

  score <- rep(0L, length(ff))

  for (p in patterns) {
    score <- score + as.integer(
      grepl(p, ff, ignore.case = TRUE)
    )
  }

  z <- data.table(
    file = ff,
    score = score
  )[score > 0][order(-score, file)]

  if (!nrow(z)) {
    stop(
      "\nCould not locate ", label, " DEG table.\n",
      "Patterns: ", paste(patterns, collapse = ", "), "\n"
    )
  }

  best <- z[score == max(score)]

  cat("\n===== CANDIDATES: ", label, " =====\n", sep = "")
  print(z[1:min(.N, 10)])

  if (nrow(best) > 1L) {
    stop(
      "\nAmbiguous ", label, " DEG file selection.\n",
      "Top-scoring files:\n",
      paste(best$file, collapse = "\n"),
      "\n\nSet the path explicitly at the top of this script.\n"
    )
  }

  best$file[[1]]
}


read_any <- function(f) {

  cat("\nReading:\n", f, "\n")

  if (grepl("\\.csv(\\.gz)?$", f, ignore.case = TRUE)) {
    fread(f)
  } else {
    fread(f, sep = "\t")
  }
}


standardize_deg <- function(x, prefix) {

  nms <- names(x)

  gene_col <- intersect(
    c(
      "gene_id",
      "ensembl_gene_id",
      "Geneid",
      "gene"
    ),
    nms
  )

  symbol_col <- intersect(
    c(
      "gene_name",
      "gene_symbol",
      "symbol",
      "external_gene_name",
      "Gene"
    ),
    nms
  )

  lfc_col <- intersect(
    c(
      "log2FoldChange",
      "log2FC",
      "logFC",
      "LFC"
    ),
    nms
  )

  padj_col <- intersect(
    c(
      "padj",
      "FDR",
      "adj.P.Val",
      "qvalue"
    ),
    nms
  )

  if (!length(gene_col) && !length(symbol_col))
    stop(prefix, ": cannot identify gene ID or gene symbol column")

  if (!length(lfc_col))
    stop(prefix, ": cannot identify log2FC column")

  if (!length(padj_col))
    stop(prefix, ": cannot identify adjusted-P column")

  lfc_col  <- lfc_col[[1]]
  padj_col <- padj_col[[1]]

  if (length(symbol_col)) {
    symbol_col <- symbol_col[[1]]
  } else {
    x[, gene_name_internal := NA_character_]
    symbol_col <- "gene_name_internal"
  }

  if (length(gene_col)) {
    gene_col <- gene_col[[1]]
  } else {
    gene_col <- symbol_col
  }

  y <- x[
    ,
    .(
      gene_id   = as.character(get(gene_col)),
      gene_name = as.character(get(symbol_col)),
      log2FC    = as.numeric(get(lfc_col)),
      padj      = as.numeric(get(padj_col))
    )
  ]

  # Strip Ensembl version if present.
  y[, gene_id := sub("\\..*$", "", gene_id)]

  # Critical: exactly one row per gene symbol before joins.
  # Prefer smallest padj, then largest absolute effect.
  y[
    ,
    abs_log2FC__ := abs(log2FC)
  ]

  y <- y[
    !is.na(gene_name) &
      gene_name != ""
  ]

  setorderv(
    y,
    cols = c(
      "gene_name",
      "padj",
      "abs_log2FC__"
    ),
    order = c(
      1L,
      1L,
      -1L
    ),
    na.last = TRUE
  )

  y <- unique(
    y,
    by = "gene_name"
  )

  y[
    ,
    abs_log2FC__ := NULL
  ]

  setnames(
    y,
    c("log2FC", "padj"),
    paste0(prefix, c("_log2FC", "_padj"))
  )

  y
}


# INPUTS
#
# If auto-detection selects ambiguously, replace NULL below
# with the exact file path.

IK1_FILE <- paste0(
  "output/figure7/source_data/",
  "Figure7_PDX2_IK1_vs_CON_DESeq2.tsv.gz"
)

ERG_FILE <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_CRISPRi_ChIP_gene_integration.tsv.gz"
)

stopifnot(
  file.exists(IK1_FILE),
  file.exists(ERG_FILE)
)


cat("\n========================================\n")
cat("INPUT TABLES\n")
cat("========================================\n")
cat("IK1: ", IK1_FILE, "\n")
cat("ERG: ", ERG_FILE, "\n")


ik1.raw <- read_any(IK1_FILE)
erg.raw <- read_any(ERG_FILE)

ik1 <- standardize_deg(ik1.raw, "IK1")
erg <- standardize_deg(erg.raw, "ERG")


# Define IKAROS DEG universe

PADJ_CUTOFF <- 0.05
LFC_CUTOFF  <- 1


ik1[
  ,
  IK1_DEG :=
    !is.na(IK1_padj) &
    IK1_padj < PADJ_CUTOFF &
    abs(IK1_log2FC) >= LFC_CUTOFF
]

erg[
  ,
  ERG_DEG :=
    !is.na(ERG_padj) &
    ERG_padj < PADJ_CUTOFF &
    abs(ERG_log2FC) >= LFC_CUTOFF
]


# Start specifically from IKAROS-regulated genes.
m <- merge(
  ik1[IK1_DEG == TRUE],
  erg,
  by = "gene_name",
  all.x = TRUE,
  suffixes = c(
    "_IK1",
    "_ERG"
  )
)

cat(
  "\nIK1 DEGs entering merge:",
  nrow(ik1[IK1_DEG == TRUE]),
  "\nMatched to ERG table:",
  sum(!is.na(m$ERG_log2FC)),
  "\nUnmatched:",
  sum(is.na(m$ERG_log2FC)),
  "\n"
)


# Primary mechanistic class

m[
  ,
  IK1_direction := fifelse(
    IK1_log2FC < 0,
    "IK1-down",
    "IK1-up"
  )
]

m[
  ,
  ERG_significant :=
    !is.na(ERG_padj) &
    ERG_padj < PADJ_CUTOFF &
    abs(ERG_log2FC) >= LFC_CUTOFF
]


m[
  ,
  mechanistic_class := fcase(

    !ERG_significant,
    "IK1-only / ERG-nonsignificant",

    sign(IK1_log2FC) == sign(ERG_log2FC),
    "IK1/ERG concordant",

    sign(IK1_log2FC) != sign(ERG_log2FC),
    "IK1/ERG opposite",

    default = "Unclassified"
  )
]


m[
  ,
  mechanistic_class := factor(
    mechanistic_class,
    levels = c(
      "IK1/ERG concordant",
      "IK1-only / ERG-nonsignificant",
      "IK1/ERG opposite",
      "Unclassified"
    )
  )
]


# Save primary classification

out.table <- m[
  ,
  .(
    gene_name,
    IK1_direction,
    mechanistic_class,
    IK1_log2FC,
    IK1_padj,
    ERG_log2FC,
    ERG_padj
  )
]

fwrite(
  out.table,
  "output/figure7/mechanism/Figure7_IKAROS_ERG_mechanistic_classes.tsv",
  sep = "\t"
)


# Counts

counts <- m[
  ,
  .N,
  by = .(
    IK1_direction,
    mechanistic_class
  )
][order(IK1_direction, mechanistic_class)]


cat("\n========================================\n")
cat("MECHANISTIC CLASS COUNTS\n")
cat("========================================\n")
print(counts)


fwrite(
  counts,
  "output/figure7/mechanism/Figure7_IKAROS_ERG_mechanistic_class_counts.tsv",
  sep = "\t"
)


# Fraction within IK1-up / IK1-down

counts[
  ,
  fraction := N / sum(N),
  by = IK1_direction
]


# Figure 1: counts

class_cols <- c(
  "IK1/ERG concordant" = "#4472C4",
  "IK1-only / ERG-nonsignificant" = "#BDBDBD",
  "IK1/ERG opposite" = "#C55A5A",
  "Unclassified" = "#E5E5E5"
)


p.count <- ggplot(
  counts,
  aes(
    x = IK1_direction,
    y = N,
    fill = mechanistic_class
  )
) +
  geom_col(
    width = 0.70,
    colour = "black",
    linewidth = 0.35
  ) +
  scale_fill_manual(
    values = class_cols,
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Number of IKAROS DEGs",
    fill = NULL,
    title = "ERG dependence partitions the IKAROS transcriptional program"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      colour = "black",
      size = 11
    ),
    axis.text.y = element_text(
      colour = "black"
    ),
    legend.position = "right",
    plot.title = element_text(
      face = "bold",
      size = 14
    )
  )


ggsave(
  "output/figure7/mechanism/Figure7_IKAROS_ERG_mechanistic_class_counts.pdf",
  p.count,
  width = 6.5,
  height = 4.5,
  useDingbats = FALSE
)


# Figure 2: fractions

p.frac <- ggplot(
  counts,
  aes(
    x = IK1_direction,
    y = fraction,
    fill = mechanistic_class
  )
) +
  geom_col(
    width = 0.70,
    colour = "black",
    linewidth = 0.35
  ) +
  scale_fill_manual(
    values = class_cols,
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = function(x) paste0(round(100 * x), "%"),
    expand = expansion(mult = c(0, 0.04))
  ) +
  labs(
    x = NULL,
    y = "Fraction of IKAROS DEGs",
    fill = NULL,
    title = "Composition of IKAROS-regulated genes"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      colour = "black",
      size = 11
    ),
    axis.text.y = element_text(
      colour = "black"
    ),
    legend.position = "right",
    plot.title = element_text(
      face = "bold",
      size = 14
    )
  )


ggsave(
  "output/figure7/mechanism/Figure7_IKAROS_ERG_mechanistic_class_fractions.pdf",
  p.frac,
  width = 6.5,
  height = 4.5,
  useDingbats = FALSE
)


# Figure 3: IK1 effect versus ERG effect
#
# This is particularly useful because it does NOT depend on
# arbitrary categorical interpretation alone.

scatter <- m[
  !is.na(IK1_log2FC) &
  !is.na(ERG_log2FC)
]


p.scatter <- ggplot(
  scatter,
  aes(
    x = IK1_log2FC,
    y = ERG_log2FC,
    colour = mechanistic_class
  )
) +
  geom_hline(
    yintercept = 0,
    colour = "grey75",
    linewidth = 0.45
  ) +
  geom_vline(
    xintercept = 0,
    colour = "grey75",
    linewidth = 0.45
  ) +
  geom_point(
    alpha = 0.70,
    size = 1.7
  ) +
  scale_colour_manual(
    values = class_cols,
    drop = FALSE
  ) +
  labs(
    x = "IKAROS induction log2FC",
    y = "ERG CRISPRi log2FC",
    colour = NULL,
    title = "IKAROS and ERG transcriptional effects"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(
      face = "bold",
      size = 14
    )
  )


ggsave(
  "output/figure7/mechanism/Figure7_IKAROS_vs_ERG_effects.pdf",
  p.scatter,
  width = 6.2,
  height = 5.2,
  useDingbats = FALSE
)


# Print examples

cat("\n========================================\n")
cat("EXAMPLE GENES BY CLASS\n")
cat("========================================\n")

for (cl in levels(m$mechanistic_class)) {

  cat("\n--- ", cl, " ---\n", sep = "")

  z <- m[
    mechanistic_class == cl
  ][
    order(IK1_padj, -abs(IK1_log2FC))
  ][
    1:min(.N, 20),
    .(
      gene_name,
      IK1_direction,
      IK1_log2FC,
      IK1_padj,
      ERG_log2FC,
      ERG_padj
    )
  ]

  print(z)
}


cat("\n========================================\n")
cat("12l mechanistic subclass analysis complete\n")
cat("========================================\n")
cat("IKAROS DEGs classified: ", nrow(m), "\n")
cat("\nOutputs:\n")
cat(
  "  Figure7_IKAROS_ERG_mechanistic_classes.tsv\n",
  "  Figure7_IKAROS_ERG_mechanistic_class_counts.tsv\n",
  "  Figure7_IKAROS_ERG_mechanistic_class_counts.pdf\n",
  "  Figure7_IKAROS_ERG_mechanistic_class_fractions.pdf\n",
  "  Figure7_IKAROS_vs_ERG_effects.pdf\n"
)
