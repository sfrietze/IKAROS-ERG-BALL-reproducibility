suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
})

loops <- fread(
  "output/figure6/source_data/Figure6G_significant_loops_FDR005.tsv"
)

# Intrachromosomal only for spatial domain construction
x <- loops[
  chr1 == chr2 &
  direction %chin% c("Gain", "Loss")
]

# ------------------------------------------------------------
# Function:
# merge significant-loop anchors separated by <= maxgap,
# then connect loops through merged anchor neighborhoods.
# ------------------------------------------------------------

cluster_domains <- function(x, maxgap_bp) {

  a <- rbind(
    x[, .(
      loop_id,
      chr = chr1,
      start = start1,
      end = end1
    )],
    x[, .(
      loop_id,
      chr = chr2,
      start = start2,
      end = end2
    )]
  )

  agr <- GRanges(
    seqnames = a$chr,
    ranges = IRanges(a$start, a$end)
  )

  merged <- reduce(
    agr,
    min.gapwidth = maxgap_bp + 1L,
    ignore.strand = TRUE
  )

  hits <- findOverlaps(
    agr,
    merged,
    ignore.strand = TRUE
  )

  a[, merged_anchor_id := NA_integer_]
  a[queryHits(hits), merged_anchor_id := subjectHits(hits)]

  # Map the two anchors of each loop
  map <- a[
    ,
    .(
      merged_nodes = list(unique(merged_anchor_id))
    ),
    by = loop_id
  ]

  # Union-find over merged anchor nodes
  nodes <- seq_along(merged)

  parent <- nodes

  find_root <- function(i) {
    while (parent[i] != i) {
      parent[i] <<- parent[parent[i]]
      i <- parent[i]
    }
    i
  }

  union_nodes <- function(i, j) {
    ri <- find_root(i)
    rj <- find_root(j)

    if (ri != rj)
      parent[rj] <<- ri
  }

  for (i in seq_len(nrow(map))) {
    z <- map$merged_nodes[[i]]

    if (length(z) >= 2)
      union_nodes(z[1], z[2])
  }

  roots <- vapply(
    nodes,
    find_root,
    integer(1)
  )

  root_levels <- unique(roots)

  node_component <- data.table(
    merged_anchor_id = nodes,
    domain_id = match(roots, root_levels)
  )

  a <- merge(
    a,
    node_component,
    by = "merged_anchor_id",
    all.x = TRUE
  )

  loop_domain <- unique(
    a[, .(loop_id, domain_id)]
  )

  # A loop should map to one connected domain.
  stopifnot(
    loop_domain[, max(.N), by = loop_id]$V1 == 1
  )

  y <- merge(
    x,
    loop_domain,
    by = "loop_id",
    all.x = TRUE
  )

  domains <- y[
    ,
    .(
      chr = unique(chr1),
      domain_start = min(c(start1, start2)),
      domain_end = max(c(end1, end2)),
      n_loops = .N,
      n_loss = sum(direction == "Loss"),
      n_gain = sum(direction == "Gain"),
      min_FDR = min(FDR),
      median_logFC = median(logFC)
    ),
    by = domain_id
  ]

  domains[
    ,
    domain_span_bp :=
      domain_end - domain_start
  ]

  domains[
    ,
    direction_class :=
      fifelse(
        n_loss > 0 & n_gain == 0,
        "Loss",
        fifelse(
          n_gain > 0 & n_loss == 0,
          "Gain",
          "Mixed"
        )
      )
  ]

  domains[
    ,
    maxgap_bp := maxgap_bp
  ]

  list(
    loops = y,
    domains = domains
  )
}

# ------------------------------------------------------------
# Sensitivity analysis
# ------------------------------------------------------------

gaps <- c(
  0L,
  10000L,
  20000L,
  50000L
)

res <- lapply(
  gaps,
  function(g)
    cluster_domains(x, g)
)

sensitivity <- rbindlist(
  lapply(
    seq_along(gaps),
    function(i) {

      d <- res[[i]]$domains

      data.table(
        maxgap_bp = gaps[i],
        n_domains = nrow(d),
        n_multiloop_domains =
          sum(d$n_loops >= 2),
        n_domains_ge5 =
          sum(d$n_loops >= 5),
        n_domains_ge10 =
          sum(d$n_loops >= 10),
        largest_domain_loops =
          max(d$n_loops)
      )
    }
  )
)

cat("\n=== DOMAIN SENSITIVITY ===\n")
print(sensitivity)

# ------------------------------------------------------------
# Primary exploratory definition = 20 kb
# ------------------------------------------------------------

primary <- res[[which(gaps == 20000L)]]

domains <- primary$domains
domain_loops <- primary$loops

setorder(
  domains,
  -n_loops,
  -domain_span_bp
)

cat("\n=== TOP 30 DIFFERENTIAL INTERACTION REGIONS (20-kb merge) ===\n")

print(
  domains[
    1:min(30, .N),
    .(
      domain_id,
      chr,
      domain_start,
      domain_end,
      domain_span_bp,
      n_loops,
      n_loss,
      n_gain,
      direction_class,
      median_logFC,
      min_FDR
    )
  ]
)

# chr8 region
cat("\n=== chr8:127-130 Mb ===\n")

print(
  domains[
    chr == "chr8" &
    domain_end >= 127000000 &
    domain_start <= 130000000
  ][order(-n_loops)]
)

# CCND2 neighborhood
cat("\n=== chr12:3.9-4.5 Mb ===\n")

print(
  domains[
    chr == "chr12" &
    domain_end >= 3900000 &
    domain_start <= 4500000
  ][order(-n_loops)]
)

fwrite(
  sensitivity,
  "output/figure6/source_data/Figure6_domain_clustering_sensitivity.tsv",
  sep = "\t"
)

fwrite(
  domains,
  "output/figure6/source_data/Figure6_differential_interaction_regions_20kb.tsv",
  sep = "\t"
)

fwrite(
  domain_loops,
  "output/figure6/source_data/Figure6_differential_interaction_region_membership_20kb.tsv",
  sep = "\t"
)
