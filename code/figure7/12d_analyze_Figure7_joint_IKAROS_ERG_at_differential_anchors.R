#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

infile <- paste0(
  "output/figure7/source_data/",
  "Figure7_differential_anchors_replicate_supported_ERG.tsv.gz"
)

out_dir <- "output/figure7/source_data"

x <- fread(infile)

stopifnot(
  all(c(
    "anchor",
    "domain_id",
    "chr",
    "start",
    "end",
    "H3K27ac_down",
    "H3K27ac_up",
    "IKAROS_CON_specific",
    "IKAROS_IK1_specific",
    "IKAROS_shared",
    "ERG_replicate_state",
    "ERG_CON_reproducible",
    "ERG_IK1_reproducible"
  ) %in% names(x))
)

x[
  ,
  IKAROS_state := fifelse(
    IKAROS_CON_specific,
    "CON_specific",
    fifelse(
      IKAROS_IK1_specific,
      "IK1_specific",
      fifelse(
        IKAROS_shared,
        "Shared",
        "None"
      )
    )
  )
]

x[
  ,
  H3K27ac_state := fifelse(
    H3K27ac_down,
    "Down",
    fifelse(
      H3K27ac_up,
      "Up",
      "Neither"
    )
  )
]

x[
  ,
  joint_state := paste(
    IKAROS_state,
    ERG_replicate_state,
    sep = "__"
  )
]

x[
  ,
  IKAROS_any :=
    IKAROS_state != "None"
]

x[
  ,
  ERG_CON_only :=
    ERG_replicate_state == "CON_only"
]

x[
  ,
  ERG_shared :=
    ERG_replicate_state == "Shared"
]

x[
  ,
  ERG_IK1_only :=
    ERG_replicate_state == "IK1_only"
]

x[
  ,
  joint_IKAROS_any_ERG_CON_only :=
    IKAROS_any &
    ERG_CON_only
]

x[
  ,
  joint_IKAROS_CONspecific_ERG_CON_only :=
    IKAROS_state == "CON_specific" &
    ERG_CON_only
]

x[
  ,
  joint_IKAROS_IK1specific_ERG_CON_only :=
    IKAROS_state == "IK1_specific" &
    ERG_CON_only
]

x[
  ,
  joint_IKAROS_shared_ERG_CON_only :=
    IKAROS_state == "Shared" &
    ERG_CON_only
]

analysis_dt <- x[
  H3K27ac_state %in% c(
    "Down",
    "Up"
  )
]

composition <- analysis_dt[
  ,
  .N,
  by = .(
    H3K27ac_state,
    IKAROS_state,
    ERG_replicate_state
  )
]

composition[
  ,
  percent_within_H3K27ac :=
    100 * N / sum(N),
  by = H3K27ac_state
]

setorder(
  composition,
  H3K27ac_state,
  IKAROS_state,
  ERG_replicate_state
)

fwrite(
  composition,
  file.path(
    out_dir,
    "Figure7_joint_IKAROS_ERG_anchor_composition.tsv"
  ),
  sep = "\t"
)

ik_comp <- analysis_dt[
  ,
  .N,
  by = .(
    H3K27ac_state,
    IKAROS_state
  )
]

ik_comp[
  ,
  percent :=
    100 * N / sum(N),
  by = H3K27ac_state
]

fwrite(
  ik_comp,
  file.path(
    out_dir,
    "Figure7_IKAROS_state_by_H3K27ac_anchor.tsv"
  ),
  sep = "\t"
)

erg_comp <- analysis_dt[
  ,
  .N,
  by = .(
    H3K27ac_state,
    ERG_replicate_state
  )
]

erg_comp[
  ,
  percent :=
    100 * N / sum(N),
  by = H3K27ac_state
]

fwrite(
  erg_comp,
  file.path(
    out_dir,
    "Figure7_ERG_state_by_H3K27ac_anchor.tsv"
  ),
  sep = "\t"
)

run_feature_test <- function(feature_col, label) {

  feature <- analysis_dt[[feature_col]]

  down_feature <- sum(
    analysis_dt$H3K27ac_state == "Down" &
    feature
  )

  down_not <- sum(
    analysis_dt$H3K27ac_state == "Down" &
    !feature
  )

  up_feature <- sum(
    analysis_dt$H3K27ac_state == "Up" &
    feature
  )

  up_not <- sum(
    analysis_dt$H3K27ac_state == "Up" &
    !feature
  )

  tab <- matrix(
    c(
      down_feature,
      down_not,
      up_feature,
      up_not
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      H3K27ac = c(
        "Down",
        "Up"
      ),
      Feature = c(
        "Present",
        "Absent"
      )
    )
  )

  ft <- fisher.test(
    tab,
    alternative = "greater"
  )

  data.table(
    feature = label,
    down_present = down_feature,
    down_absent = down_not,
    up_present = up_feature,
    up_absent = up_not,
    down_fraction =
      down_feature /
      (down_feature + down_not),
    up_fraction =
      up_feature /
      (up_feature + up_not),
    fold_enrichment =
      (
        down_feature /
        (down_feature + down_not)
      ) /
      (
        up_feature /
        (up_feature + up_not)
      ),
    odds_ratio = unname(
      ft$estimate
    ),
    conf_low = ft$conf.int[1],
    conf_high = ft$conf.int[2],
    pvalue = ft$p.value
  )
}

feature_tests <- rbindlist(
  list(
    run_feature_test(
      "ERG_CON_only",
      "ERG_CON_only"
    ),
    run_feature_test(
      "IKAROS_any",
      "IKAROS_any"
    ),
    run_feature_test(
      "joint_IKAROS_any_ERG_CON_only",
      "IKAROS_any_and_ERG_CON_only"
    ),
    run_feature_test(
      "joint_IKAROS_CONspecific_ERG_CON_only",
      "IKAROS_CON_specific_and_ERG_CON_only"
    ),
    run_feature_test(
      "joint_IKAROS_IK1specific_ERG_CON_only",
      "IKAROS_IK1_specific_and_ERG_CON_only"
    ),
    run_feature_test(
      "joint_IKAROS_shared_ERG_CON_only",
      "IKAROS_shared_and_ERG_CON_only"
    )
  )
)

feature_tests[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

setorder(
  feature_tests,
  FDR,
  pvalue
)

fwrite(
  feature_tests,
  file.path(
    out_dir,
    "Figure7_joint_IKAROS_ERG_anchor_enrichment_statistics.tsv"
  ),
  sep = "\t"
)

all_joint_states <- sort(
  unique(
    analysis_dt$joint_state
  )
)

joint_tests <- rbindlist(
  lapply(
    all_joint_states,
    function(js) {

      tmp_col <- analysis_dt$joint_state == js

      down_present <- sum(
        analysis_dt$H3K27ac_state == "Down" &
        tmp_col
      )

      down_absent <- sum(
        analysis_dt$H3K27ac_state == "Down" &
        !tmp_col
      )

      up_present <- sum(
        analysis_dt$H3K27ac_state == "Up" &
        tmp_col
      )

      up_absent <- sum(
        analysis_dt$H3K27ac_state == "Up" &
        !tmp_col
      )

      tab <- matrix(
        c(
          down_present,
          down_absent,
          up_present,
          up_absent
        ),
        nrow = 2,
        byrow = TRUE
      )

      ft <- fisher.test(
        tab,
        alternative = "greater"
      )

      data.table(
        joint_state = js,
        down_present = down_present,
        down_total = sum(
          analysis_dt$H3K27ac_state == "Down"
        ),
        up_present = up_present,
        up_total = sum(
          analysis_dt$H3K27ac_state == "Up"
        ),
        down_fraction =
          down_present /
          sum(
            analysis_dt$H3K27ac_state == "Down"
          ),
        up_fraction =
          up_present /
          sum(
            analysis_dt$H3K27ac_state == "Up"
          ),
        odds_ratio = unname(
          ft$estimate
        ),
        conf_low = ft$conf.int[1],
        conf_high = ft$conf.int[2],
        pvalue = ft$p.value
      )
    }
  )
)

joint_tests[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

setorder(
  joint_tests,
  FDR,
  pvalue
)

fwrite(
  joint_tests,
  file.path(
    out_dir,
    "Figure7_all_joint_IKAROS_ERG_state_enrichment.tsv"
  ),
  sep = "\t"
)

itga6 <- x[
  domain_id == 585,
  .(
    anchor,
    anchor_degree,
    H3K27ac_state,
    IKAROS_state,
    ERG_CON_rep1,
    ERG_CON_rep2,
    ERG_IK1_rep1,
    ERG_IK1_rep2,
    ERG_replicate_state,
    joint_state
  )
]

fwrite(
  itga6,
  file.path(
    out_dir,
    "Figure7_ITGA6_domain585_joint_IKAROS_ERG_states.tsv"
  ),
  sep = "\t"
)

cat("\n===== IKAROS STATE BY H3K27AC =====\n")
print(
  ik_comp[
    order(
      H3K27ac_state,
      -N
    )
  ]
)

cat("\n===== ERG STATE BY H3K27AC =====\n")
print(
  erg_comp[
    order(
      H3K27ac_state,
      -N
    )
  ]
)

cat("\n===== JOINT IKAROS x ERG COMPOSITION =====\n")
print(
  composition[
    N > 0
  ][
    order(
      H3K27ac_state,
      -N
    )
  ]
)

cat("\n===== PRESPECIFIED ENRICHMENT TESTS =====\n")
print(feature_tests)

cat("\n===== ALL JOINT-STATE ENRICHMENT TESTS =====\n")
print(
  joint_tests[
    order(FDR, pvalue)
  ]
)

cat("\n===== ITGA6 DOMAIN 585 =====\n")
print(itga6)

cat("\nJoint IKAROS/ERG anchor analysis complete.\n")
