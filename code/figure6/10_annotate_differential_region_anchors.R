suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
})

loops <- fread(
  "output/figure6/source_data/Figure6_differential_interaction_region_membership_20kb.tsv"
)

domains <- fread(
  "output/figure6/source_data/Figure6_differential_interaction_regions_annotated.tsv"
)

read_bed_gr <- function(path) {
  x <- fread(
    path,
    header = FALSE,
    fill = TRUE
  )

  GRanges(
    seqnames = x[[1]],
    ranges = IRanges(
      start = as.integer(x[[2]]) + 1L,
      end = as.integer(x[[3]])
    )
  )
}

h3_down <- read_bed_gr(
  "data/figure5/regions/H3K27ac_down_centered.bed"
)

h3_up <- read_bed_gr(
  "data/figure5/regions/H3K27ac_up_centered.bed"
)

ik_con <- read_bed_gr(
  "data/figure3/ikaros/IKAROS_CON_specific.bed"
)

ik_ik1 <- read_bed_gr(
  "data/figure3/ikaros/IKAROS_IK1_specific.bed"
)

ik_shared <- read_bed_gr(
  "data/figure3/ikaros/IKAROS_shared.bed"
)

erg_con <- read_bed_gr(
  "data/figure3/motifs/regions/ERG_CON_only.bed"
)

erg_ik1 <- read_bed_gr(
  "data/figure3/motifs/regions/ERG_IK1_only.bed"
)

erg_shared <- read_bed_gr(
  "data/figure3/motifs/regions/ERG_shared.bed"
)

a1 <- loops[
  ,
  .(
    domain_id,
    loop_id,
    direction,
    chr = chr1,
    start = start1,
    end = end1
  )
]

a2 <- loops[
  ,
  .(
    domain_id,
    loop_id,
    direction,
    chr = chr2,
    start = start2,
    end = end2
  )
]

a <- rbind(
  a1,
  a2
)

a[
  ,
  anchor := sprintf(
    "%s:%d-%d",
    chr,
    start,
    end
  )
]

anchor_degree <- a[
  ,
  .(
    anchor_degree = uniqueN(loop_id)
  ),
  by = .(
    domain_id,
    anchor,
    chr,
    start,
    end
  )
]

gr <- GRanges(
  seqnames = anchor_degree$chr,
  ranges = IRanges(
    anchor_degree$start,
    anchor_degree$end
  )
)

anchor_degree[
  ,
  H3K27ac_down := countOverlaps(
    gr,
    h3_down,
    ignore.strand = TRUE
  ) > 0
]

anchor_degree[
  ,
  H3K27ac_up := countOverlaps(
    gr,
    h3_up,
    ignore.strand = TRUE
  ) > 0
]

anchor_degree[
  ,
  IKAROS_CON_specific := countOverlaps(
    gr,
    ik_con,
    ignore.strand = TRUE
  ) > 0
]

anchor_degree[
  ,
  IKAROS_IK1_specific := countOverlaps(
    gr,
    ik_ik1,
    ignore.strand = TRUE
  ) > 0
]

anchor_degree[
  ,
  IKAROS_shared := countOverlaps(
    gr,
    ik_shared,
    ignore.strand = TRUE
  ) > 0
]

anchor_degree[
  ,
  ERG_CON_only := countOverlaps(
    gr,
    erg_con,
    ignore.strand = TRUE
  ) > 0
]

anchor_degree[
  ,
  ERG_IK1_only := countOverlaps(
    gr,
    erg_ik1,
    ignore.strand = TRUE
  ) > 0
]

anchor_degree[
  ,
  ERG_shared := countOverlaps(
    gr,
    erg_shared,
    ignore.strand = TRUE
  ) > 0
]

anchor_degree[
  ,
  IKAROS_any :=
    IKAROS_CON_specific |
    IKAROS_IK1_specific |
    IKAROS_shared
]

anchor_degree[
  ,
  ERG_any :=
    ERG_CON_only |
    ERG_IK1_only |
    ERG_shared
]

region_reg <- anchor_degree[
  ,
  .(
    n_unique_anchors = .N,
    max_anchor_degree = max(anchor_degree),

    n_H3K27ac_down =
      sum(H3K27ac_down),

    n_H3K27ac_up =
      sum(H3K27ac_up),

    n_IKAROS =
      sum(IKAROS_any),

    n_IKAROS_CON_specific =
      sum(IKAROS_CON_specific),

    n_IKAROS_IK1_specific =
      sum(IKAROS_IK1_specific),

    n_ERG =
      sum(ERG_any),

    n_ERG_CON_only =
      sum(ERG_CON_only),

    n_ERG_IK1_only =
      sum(ERG_IK1_only)
  ),
  by = domain_id
]

out <- merge(
  domains,
  region_reg,
  by = "domain_id",
  all.x = TRUE
)

setorder(
  out,
  -n_loops,
  -max_anchor_degree
)

fwrite(
  anchor_degree,
  "output/figure6/source_data/Figure6_differential_region_anchor_annotations.tsv",
  sep = "\t"
)

fwrite(
  out,
  "output/figure6/source_data/Figure6_differential_interaction_regions_final.tsv",
  sep = "\t"
)

cat("\n=== TOP 20 REGULATORY DOMAINS ===\n")

print(
  out[
    1:min(20, .N),
    .(
      domain_id,
      chr,
      domain_start,
      domain_end,
      n_loops,
      direction_class,
      max_anchor_degree,
      n_H3K27ac_down,
      n_H3K27ac_up,
      n_IKAROS,
      n_ERG,
      DEG_genes_inside
    )
  ]
)

cat("\n=== CCDC26 DOMAIN ===\n")

print(
  out[
    chr == "chr8" &
    domain_start == 129410000 &
    domain_end == 129690000
  ]
)
