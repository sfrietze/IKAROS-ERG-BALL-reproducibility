suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(igraph)
})

# ============================================================
# Figure 6 systematic differential HiChIP network analysis
#
# Primary differential-loop definition:
#   FDR < 0.05
#
# Important:
#   - no minimum loop-distance filter
#   - no gene/locus preselection
#   - connected components are defined only by shared anchors
# ============================================================

dir.create(
  "output/figure6/source_data",
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 1. Load canonical differential-loop object
# ------------------------------------------------------------

x <- as.data.table(
  readRDS("data/figure6/Figure6B_HiChIP_differential_loops.rds")
)

stopifnot(
  all(c(
    "chr1", "start1", "end1",
    "chr2", "start2", "end2",
    "logFC", "PValue", "FDR"
  ) %in% names(x))
)

x[, loop_id := sprintf(
  "%s:%d-%d__%s:%d-%d",
  chr1, start1, end1,
  chr2, start2, end2
)]

x[, direction := fifelse(
  logFC > 0, "Gain",
  fifelse(logFC < 0, "Loss", "No_change")
)]

x[, span_bp := fifelse(
  chr1 == chr2,
  abs(start2 - start1),
  NA_integer_
)]

# ------------------------------------------------------------
# 2. Primary significant-loop set
# ------------------------------------------------------------

sig <- x[
  !is.na(FDR) &
  FDR < 0.05 &
  direction %chin% c("Gain", "Loss")
]

cat("\n=== PRIMARY DIFFERENTIAL LOOP SET ===\n")
cat("All tested:", nrow(x), "\n")
cat("FDR < 0.05:", nrow(sig), "\n\n")

print(sig[, .N, by = direction][order(direction)])

# Preserve complete significant-loop table.
fwrite(
  sig,
  "output/figure6/source_data/Figure6G_significant_loops_FDR005.tsv",
  sep = "\t"
)

# ------------------------------------------------------------
# 3. Construct unique anchor table
# ------------------------------------------------------------

a1 <- sig[, .(
  loop_id,
  direction,
  logFC,
  FDR,
  chr = chr1,
  start = start1,
  end = end1,
  anchor_side = 1L
)]

a2 <- sig[, .(
  loop_id,
  direction,
  logFC,
  FDR,
  chr = chr2,
  start = start2,
  end = end2,
  anchor_side = 2L
)]

loop_anchors <- rbind(a1, a2)

loop_anchors[, anchor := sprintf(
  "%s:%d-%d",
  chr, start, end
)]

# ------------------------------------------------------------
# 4. Graph: anchors = nodes, loops = edges
# ------------------------------------------------------------

edges <- sig[, .(
  from = sprintf("%s:%d-%d", chr1, start1, end1),
  to   = sprintf("%s:%d-%d", chr2, start2, end2),
  loop_id,
  direction,
  logFC,
  FDR
)]

g <- graph_from_data_frame(
  edges,
  directed = FALSE
)

comp <- components(g)

anchor_components <- data.table(
  anchor = names(comp$membership),
  component_id = as.integer(comp$membership)
)

anchor_degree <- data.table(
  anchor = names(degree(g)),
  degree = as.integer(degree(g))
)

anchors <- unique(
  loop_anchors[, .(anchor, chr, start, end)]
)

anchors <- merge(
  anchors,
  anchor_components,
  by = "anchor",
  all.x = TRUE
)

anchors <- merge(
  anchors,
  anchor_degree,
  by = "anchor",
  all.x = TRUE
)

# ------------------------------------------------------------
# 5. Assign component IDs to loops
# ------------------------------------------------------------

sig[, anchor1 := sprintf(
  "%s:%d-%d", chr1, start1, end1
)]

sig <- merge(
  sig,
  anchor_components[
    ,
    .(
      anchor1 = anchor,
      component_id
    )
  ],
  by = "anchor1",
  all.x = TRUE
)

# ------------------------------------------------------------
# 6. Component-level summaries
# ------------------------------------------------------------

component_summary <- sig[
  ,
  .(
    n_loops = .N,
    n_gain = sum(direction == "Gain"),
    n_loss = sum(direction == "Loss"),
    median_logFC = median(logFC, na.rm = TRUE),
    min_FDR = min(FDR, na.rm = TRUE),
    chromosomes = paste(
      sort(unique(c(chr1, chr2))),
      collapse = ","
    )
  ),
  by = component_id
]

anchor_summary <- anchors[
  ,
  .(
    n_anchors = .N,
    max_anchor_degree = max(degree),
    chromosome_count = uniqueN(chr),
    chr = if (uniqueN(chr) == 1) unique(chr) else NA_character_,
    component_start = if (uniqueN(chr) == 1) min(start) else NA_integer_,
    component_end = if (uniqueN(chr) == 1) max(end) else NA_integer_
  ),
  by = component_id
]

anchor_summary[
  ,
  component_span_bp :=
    component_end - component_start
]

component_summary <- merge(
  component_summary,
  anchor_summary,
  by = "component_id",
  all.x = TRUE
)

component_summary[
  ,
  direction_class := fifelse(
    n_gain > 0 & n_loss == 0,
    "Gain",
    fifelse(
      n_loss > 0 & n_gain == 0,
      "Loss",
      "Mixed"
    )
  )
]

setorder(
  component_summary,
  -n_loops,
  -max_anchor_degree
)

# ------------------------------------------------------------
# 7. Write structural results
# ------------------------------------------------------------

fwrite(
  anchors,
  "output/figure6/source_data/Figure6G_significant_anchors.tsv",
  sep = "\t"
)

fwrite(
  component_summary,
  "output/figure6/source_data/Figure6G_differential_components.tsv",
  sep = "\t"
)

# ------------------------------------------------------------
# 8. Console summary
# ------------------------------------------------------------

cat("\n=== NETWORK SUMMARY ===\n")
cat("Significant loops:", nrow(sig), "\n")
cat("Unique anchors:", nrow(anchors), "\n")
cat("Connected components:", nrow(component_summary), "\n")

cat("\nComponent direction:\n")
print(
  component_summary[
    ,
    .N,
    by = direction_class
  ][order(direction_class)]
)

cat("\nLargest components:\n")

print(
  component_summary[
    1:min(20, .N),
    .(
      component_id,
      chr,
      component_start,
      component_end,
      component_span_bp,
      n_loops,
      n_anchors,
      max_anchor_degree,
      n_loss,
      n_gain,
      direction_class
    )
  ]
)

cat("\nLoop span distribution:\n")

print(
  sig[
    !is.na(span_bp),
    .(
      N = .N,
      median_span_bp = median(span_bp),
      Q1 = quantile(span_bp, 0.25),
      Q3 = quantile(span_bp, 0.75),
      max_span_bp = max(span_bp)
    ),
    by = direction
  ]
)

cat("\nDone.\n")
