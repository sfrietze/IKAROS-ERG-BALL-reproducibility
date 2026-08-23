#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

## Input / output

infile <- paste0(
  "output/figure7/final/source_data/",
  "Figure7_120_concordant_genes_replicate_supported_ERG_binding.tsv"
)

outdir <- "output/figure7/final/source_data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(infile))

x <- fread(infile)

required <- c(
  "gene_name",
  "direction",
  "rescued",
  "IK1_log2FC",
  "ERG_log2FC",
  "rescue_high_log2FC",
  "ERG_CON_2of2_within_50kb",
  "ERG_IK1_2of2_within_50kb"
)

stopifnot(all(required %in% names(x)))
stopifnot(nrow(x) == 120L)

## Define ERG occupancy states

x[
  ,
  ERG_occupancy_state := fcase(
    ERG_CON_2of2_within_50kb &
      ERG_IK1_2of2_within_50kb,
    "ERG retained",

    ERG_CON_2of2_within_50kb &
      !ERG_IK1_2of2_within_50kb,
    "ERG lost after IK1",

    !ERG_CON_2of2_within_50kb &
      ERG_IK1_2of2_within_50kb,
    "ERG gained after IK1",

    default = "ERG absent"
  )
]

state_levels <- c(
  "ERG lost after IK1",
  "ERG retained",
  "ERG gained after IK1",
  "ERG absent"
)

x[
  ,
  ERG_occupancy_state := factor(
    ERG_occupancy_state,
    levels = state_levels
  )
]

cat("\n===== ERG OCCUPANCY STATES: 120 GENES =====\n")

print(
  x[
    ,
    .N,
    by = .(
      direction,
      ERG_occupancy_state
    )
  ][
    order(
      direction,
      ERG_occupancy_state
    )
  ]
)

## Rescue frequency by ERG occupancy state

summary <- x[
  ,
  .(
    N = .N,
    rescued_N = sum(rescued),
    not_rescued_N = sum(!rescued),
    rescue_percent = 100 * mean(rescued)
  ),
  by = .(
    direction,
    ERG_occupancy_state
  )
][
  order(
    direction,
    ERG_occupancy_state
  )
]

cat("\n===== RESCUE FREQUENCY BY ERG OCCUPANCY STATE =====\n")
print(summary)

## All genes irrespective of direction

summary_all <- x[
  ,
  .(
    N = .N,
    rescued_N = sum(rescued),
    not_rescued_N = sum(!rescued),
    rescue_percent = 100 * mean(rescued)
  ),
  by = ERG_occupancy_state
][
  order(ERG_occupancy_state)
]

cat("\n===== ALL CONCORDANT GENES =====\n")
print(summary_all)

## Primary Fisher test
##
## Hypothesis:
## genes losing ERG occupancy after IK1 are more likely
## to be rescued than genes without this occupancy change.

run_lost_test <- function(dd, label) {

  lost <- (
    dd$ERG_occupancy_state ==
      "ERG lost after IK1"
  )

  a <- sum(lost & dd$rescued)
  b <- sum(lost & !dd$rescued)

  c <- sum(!lost & dd$rescued)
  d <- sum(!lost & !dd$rescued)

  tab <- matrix(
    c(
      a, b,
      c, d
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      ERG_state = c(
        "Lost_after_IK1",
        "Other"
      ),
      Rescue = c(
        "Rescued",
        "Not_rescued"
      )
    )
  )

  ft <- fisher.test(tab)

  data.table(
    direction = label,

    lost_N = a + b,
    lost_rescued_N = a,
    lost_rescue_percent =
      if ((a + b) > 0)
        100 * a / (a + b)
      else
        NA_real_,

    other_N = c + d,
    other_rescued_N = c,
    other_rescue_percent =
      if ((c + d) > 0)
        100 * c / (c + d)
      else
        NA_real_,

    odds_ratio =
      unname(ft$estimate),

    conf_low =
      ft$conf.int[1],

    conf_high =
      ft$conf.int[2],

    fisher_p =
      ft$p.value
  )
}

tests <- rbindlist(
  list(
    run_lost_test(
      x,
      "All concordant"
    ),

    run_lost_test(
      x[direction == "Shared down"],
      "Shared down"
    ),

    run_lost_test(
      x[direction == "Shared up"],
      "Shared up"
    )
  )
)

tests[
  ,
  fisher_FDR :=
    p.adjust(
      fisher_p,
      method = "BH"
    )
]

cat("\n===== PRIMARY TEST: ERG LOST AFTER IK1 =====\n")
print(tests)

## Pairwise state-vs-state Fisher tests

states_present <- intersect(
  state_levels,
  as.character(
    unique(x$ERG_occupancy_state)
  )
)

pair_list <- list()
k <- 1L

for (
  dir in c(
    "All concordant",
    "Shared down",
    "Shared up"
  )
) {

  dd <- if (dir == "All concordant") {
    copy(x)
  } else {
    x[direction == dir]
  }

  pairs <- combn(
    states_present,
    2,
    simplify = FALSE
  )

  for (pp in pairs) {

    z <- dd[
      ERG_occupancy_state %in% pp
    ]

    if (
      uniqueN(z$ERG_occupancy_state) < 2L
    ) {
      next
    }

    a_state <- pp[1]
    b_state <- pp[2]

    aa <- z[
      ERG_occupancy_state == a_state
    ]

    bb <- z[
      ERG_occupancy_state == b_state
    ]

    mat <- matrix(
      c(
        sum(aa$rescued),
        sum(!aa$rescued),
        sum(bb$rescued),
        sum(!bb$rescued)
      ),
      nrow = 2,
      byrow = TRUE
    )

    ft <- fisher.test(mat)

    pair_list[[k]] <- data.table(
      direction = dir,

      state_A = a_state,
      state_A_N = nrow(aa),
      state_A_rescued =
        sum(aa$rescued),
      state_A_rescue_percent =
        100 * mean(aa$rescued),

      state_B = b_state,
      state_B_N = nrow(bb),
      state_B_rescued =
        sum(bb$rescued),
      state_B_rescue_percent =
        100 * mean(bb$rescued),

      odds_ratio =
        unname(ft$estimate),

      fisher_p =
        ft$p.value
    )

    k <- k + 1L
  }
}

pairwise <- rbindlist(
  pair_list,
  fill = TRUE
)

pairwise[
  ,
  fisher_FDR :=
    p.adjust(
      fisher_p,
      method = "BH"
    )
]

cat("\n===== PAIRWISE OCCUPANCY-STATE TESTS =====\n")
print(pairwise)

## Gene lists

gene_table <- x[
  ,
  .(
    gene_name,
    direction,
    ERG_occupancy_state,
    rescued,
    IK1_log2FC,
    ERG_log2FC,
    rescue_high_log2FC,
    ERG_CON_2of2_within_50kb,
    ERG_IK1_2of2_within_50kb
  )
][
  order(
    direction,
    ERG_occupancy_state,
    -rescued,
    gene_name
  )
]

cat("\n===== ERG LOST AFTER IK1 GENES =====\n")

print(
  gene_table[
    ERG_occupancy_state ==
      "ERG lost after IK1"
  ]
)

cat("\n===== ERG LOST + RESCUED GENES =====\n")

print(
  gene_table[
    ERG_occupancy_state ==
      "ERG lost after IK1" &
      rescued == TRUE
  ]
)

## ITGA6 sanity check

cat("\n===== ITGA6 =====\n")

print(
  gene_table[
    gene_name == "ITGA6"
  ]
)

## Save

fwrite(
  gene_table,
  file.path(
    outdir,
    "Figure7_120_ERG_occupancy_state_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary,
  file.path(
    outdir,
    "Figure7_120_ERG_occupancy_state_rescue_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  tests,
  file.path(
    outdir,
    "Figure7_120_ERG_lost_after_IK1_rescue_Fisher.tsv"
  ),
  sep = "\t"
)

fwrite(
  pairwise,
  file.path(
    outdir,
    "Figure7_120_ERG_occupancy_state_pairwise_Fisher.tsv"
  ),
  sep = "\t"
)

cat(
  "\nWritten outputs to:",
  outdir,
  "\n"
)
