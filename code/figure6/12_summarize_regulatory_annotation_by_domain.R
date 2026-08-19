suppressPackageStartupMessages({
  library(data.table)
})

domain_file <- "output/figure6/source_data/Figure6G_differential_regions_ranked.tsv"
anchor_file <- "output/figure6/source_data/Figure6_differential_region_anchor_annotations.tsv"

domains <- fread(domain_file)
anchors <- fread(anchor_file)

required_domain <- c(
  "domain_id",
  "rank",
  "n_loops",
  "direction_class"
)

required_anchor <- c(
  "domain_id",
  "anchor",
  "H3K27ac_down",
  "H3K27ac_up",
  "IKAROS_CON_specific",
  "IKAROS_IK1_specific",
  "IKAROS_shared",
  "ERG_CON_only",
  "ERG_IK1_only",
  "ERG_shared",
  "IKAROS_any",
  "ERG_any"
)

missing_domain <- setdiff(
  required_domain,
  names(domains)
)

missing_anchor <- setdiff(
  required_anchor,
  names(anchors)
)

if (length(missing_domain)) {
  stop(
    "Missing domain columns: ",
    paste(missing_domain, collapse = ", ")
  )
}

if (length(missing_anchor)) {
  stop(
    "Missing anchor columns: ",
    paste(missing_anchor, collapse = ", ")
  )
}

to_binary <- function(x) {
  as.integer(
    !is.na(x) &
    as.numeric(x) > 0
  )
}

for (v in c(
  "H3K27ac_down",
  "H3K27ac_up",
  "IKAROS_CON_specific",
  "IKAROS_IK1_specific",
  "IKAROS_shared",
  "ERG_CON_only",
  "ERG_IK1_only",
  "ERG_shared",
  "IKAROS_any",
  "ERG_any"
)) {
  anchors[
    ,
    (v) := to_binary(get(v))
  ]
}

ann <- anchors[
  ,
  .(
    n_annotated_anchors = uniqueN(anchor),

    ann_H3K27ac_down =
      sum(H3K27ac_down),

    ann_H3K27ac_up =
      sum(H3K27ac_up),

    ann_IKAROS =
      sum(IKAROS_any),

    ann_IKAROS_CON_specific =
      sum(IKAROS_CON_specific),

    ann_IKAROS_IK1_specific =
      sum(IKAROS_IK1_specific),

    ann_IKAROS_shared =
      sum(IKAROS_shared),

    ann_ERG =
      sum(ERG_any),

    ann_ERG_CON_only =
      sum(ERG_CON_only),

    ann_ERG_IK1_only =
      sum(ERG_IK1_only),

    ann_ERG_shared =
      sum(ERG_shared)
  ),
  by = domain_id
]

ann[
  n_annotated_anchors > 0,
  `:=`(
    frac_H3K27ac_down =
      ann_H3K27ac_down /
      n_annotated_anchors,

    frac_H3K27ac_up =
      ann_H3K27ac_up /
      n_annotated_anchors,

    frac_IKAROS =
      ann_IKAROS /
      n_annotated_anchors,

    frac_IKAROS_CON_specific =
      ann_IKAROS_CON_specific /
      n_annotated_anchors,

    frac_IKAROS_IK1_specific =
      ann_IKAROS_IK1_specific /
      n_annotated_anchors,

    frac_ERG =
      ann_ERG /
      n_annotated_anchors,

    frac_ERG_CON_only =
      ann_ERG_CON_only /
      n_annotated_anchors,

    frac_ERG_IK1_only =
      ann_ERG_IK1_only /
      n_annotated_anchors
  )
]

out <- merge(
  domains,
  ann,
  by = "domain_id",
  all.x = TRUE
)

setorder(
  out,
  rank
)

safe_median <- function(z) {
  z <- as.numeric(z)
  z <- z[is.finite(z)]

  if (!length(z)) {
    return(NA_real_)
  }

  median(z)
}

summary_direction <- out[
  !is.na(n_annotated_anchors) &
    n_annotated_anchors > 0,
  .(
    domains = as.integer(.N),

    median_loops =
      as.numeric(median(n_loops)),

    median_frac_H3K27ac_down =
      safe_median(frac_H3K27ac_down),

    median_frac_H3K27ac_up =
      safe_median(frac_H3K27ac_up),

    median_frac_IKAROS =
      safe_median(frac_IKAROS),

    median_frac_ERG =
      safe_median(frac_ERG),

    domains_H3K27ac_down =
      as.integer(sum(
        ann_H3K27ac_down > 0,
        na.rm = TRUE
      )),

    domains_H3K27ac_up =
      as.integer(sum(
        ann_H3K27ac_up > 0,
        na.rm = TRUE
      )),

    domains_IKAROS =
      as.integer(sum(
        ann_IKAROS > 0,
        na.rm = TRUE
      )),

    domains_ERG =
      as.integer(sum(
        ann_ERG > 0,
        na.rm = TRUE
      ))
  ),
  by = direction_class
][
  order(direction_class)
]

cat("\n=== ANNOTATION BY DIRECTION ===\n")
print(summary_direction)

cat("\n=== TOP 20 REGIONS WITH REGULATORY ANNOTATION ===\n")

print(
  out[
    rank <= 20,
    .(
      rank,
      domain_id,
      chr,
      domain_start,
      domain_end,
      n_loops,
      direction_class,
      n_annotated_anchors,
      frac_H3K27ac_down,
      frac_H3K27ac_up,
      frac_IKAROS,
      frac_ERG,
      DEG_genes_inside
    )
  ]
)

cat("\n=== CCDC26 DOMAIN ===\n")

print(
  out[
    chr == "chr8" &
      domain_start == 129410000 &
      domain_end == 129690000,
    .(
      rank,
      domain_id,
      n_loops,
      direction_class,
      n_annotated_anchors,

      ann_H3K27ac_down,
      frac_H3K27ac_down,

      ann_H3K27ac_up,
      frac_H3K27ac_up,

      ann_IKAROS,
      frac_IKAROS,

      ann_IKAROS_CON_specific,
      ann_IKAROS_IK1_specific,
      ann_IKAROS_shared,

      ann_ERG,
      frac_ERG,

      ann_ERG_CON_only,
      ann_ERG_IK1_only,
      ann_ERG_shared,

      DEG_genes_inside
    )
  ]
)

fwrite(
  out,
  "output/figure6/source_data/Figure6_differential_regions_regulatory_annotation.tsv",
  sep = "\t"
)

fwrite(
  summary_direction,
  "output/figure6/source_data/Figure6_differential_regions_annotation_summary.tsv",
  sep = "\t"
)
