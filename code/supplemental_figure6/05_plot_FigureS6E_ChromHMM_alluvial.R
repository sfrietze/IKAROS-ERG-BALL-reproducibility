#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggalluvial)
  library(IKdata)
})

project_dir <- normalizePath(".", mustWork = TRUE)

data_dir <- file.path(
  project_dir,
  "data",
  "supplemental_figure6_histone",
  "chromHMM"
)

outdir <- file.path(
  project_dir,
  "output",
  "supplemental_figure6_histone"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

anno_file <- file.path(
  data_dir,
  "chromHMM_state_annotation_SF.csv"
)

sciddo_file <- file.path(
  data_dir,
  "sciddo_anno_dt.by_pair.Rds"
)

model_df <- IKdata::chip.load_chromHMM_emissions() |>
  as.data.table()

anno_dt <- fread(
  anno_file
)

col_dt <- anno_dt[
  ,
  .(
    chromHMM_state = query_name,
    hex_col
  )
]

state_color_df <- unique(
  model_df[
    ,
    .(
      state,
      state_category,
      color,
      chromHMM_state
    )
  ]
)

state_color_df <- merge(
  state_color_df,
  col_dt,
  by = "chromHMM_state"
)

tmp <- unique(
  state_color_df[
    ,
    .(
      state_category,
      hex_col
    )
  ]
)

tmp <- tmp[
  order(state_category)
]

tmp[
  ,
  i := seq_len(.N)
]

tmp <- tmp[
  !i %in% c(2, 4, 13)
]

tmp[
  ,
  i := seq_len(.N)
]

tmp[
  state_category == "CTCF",
  hex_col := "purple"
]

tmp[
  state_category == "ZNF/Rpts",
  hex_col := "#bebada"
]

tmp[
  state_category == "Het",
  hex_col := "#8A91D0"
]

tmp[
  state_category == "ReprPC",
  hex_col := "#808080"
]

cat_colors <- tmp$hex_col
names(cat_colors) <- tmp$state_category

sciddo_anno_dt <- readRDS(
  sciddo_file
)[[1]]

k_gfp <- grepl(
  "GFP",
  colnames(sciddo_anno_dt)
) |
  colnames(sciddo_anno_dt) == "id"

sciddo_anno_dt_gfp <- sciddo_anno_dt[
  ,
  k_gfp,
  with = FALSE
]

sciddo_anno_dt_gfp <- melt(
  sciddo_anno_dt_gfp,
  id.vars = "id"
)

sciddo_anno_dt_gfp[
  ,
  c(
    "treatment",
    "state"
  ) := tstrsplit(
    variable,
    "_"
  )
]

sciddo_anno_dt_gfp[
  ,
  rnk := frank(
    -value,
    ties.method = "first"
  ),
  by = id
]

sciddo_anno_dt_gfp <- sciddo_anno_dt_gfp[
  rnk == 1
]

k_ik <- grepl(
  "IK",
  colnames(sciddo_anno_dt)
) |
  colnames(sciddo_anno_dt) == "id"

sciddo_anno_dt_ik <- sciddo_anno_dt[
  ,
  k_ik,
  with = FALSE
]

sciddo_anno_dt_ik <- melt(
  sciddo_anno_dt_ik,
  id.vars = "id"
)

sciddo_anno_dt_ik[
  ,
  c(
    "treatment",
    "state"
  ) := tstrsplit(
    variable,
    "_"
  )
]

sciddo_anno_dt_ik[
  ,
  rnk := frank(
    -value,
    ties.method = "first"
  ),
  by = id
]

sciddo_anno_dt_ik <- sciddo_anno_dt_ik[
  rnk == 1
]

alluv_dt_all <- merge(
  sciddo_anno_dt_gfp[
    ,
    .(
      id,
      from_treatment = treatment,
      from_state = state
    )
  ],
  sciddo_anno_dt_ik[
    ,
    .(
      id,
      to_treatment = treatment,
      to_state = state
    )
  ],
  by = "id"
)

alluv_dt <- alluv_dt_all[
  ,
  .N,
  by = .(
    from_treatment,
    from_state,
    to_treatment,
    to_state
  )
][
  order(
    N,
    decreasing = TRUE
  )
]

alluv_dt[
  ,
  comb := paste(
    from_state,
    to_state
  )
]

plot_dt <- melt(
  alluv_dt,
  id.vars = c(
    "comb",
    "N"
  ),
  measure.vars = c(
    "from_state",
    "to_state"
  ),
  variable.name = "treatment",
  value.name = "state"
)

e_to_s_states_df <- unique(
  model_df[
    ,
    .(
      original_state,
      chromHMM_state
    )
  ]
)

e_to_s_states <- as.character(
  e_to_s_states_df$original_state
)

names(e_to_s_states) <-
  e_to_s_states_df$chromHMM_state

plot_dt[
  ,
  state := e_to_s_states[
    as.character(state)
  ]
]

s_state_lev <- levels(
  model_df$original_state
)

plot_dt[
  ,
  state := factor(
    state,
    levels = s_state_lev
  )
]

cat_df <- unique(
  model_df[
    ,
    .(
      state = chromHMM_state,
      state_category
    )
  ]
)

state_names <- as.character(
  cat_df$state_category
)

names(state_names) <- cat_df$state

names(state_names) <-
  e_to_s_states[
    names(state_names)
  ]

plot_dt[
  ,
  state_names := state_names[
    as.character(state)
  ]
]

plot_dt[
  treatment == "from_state",
  treatment := "Control"
]

plot_dt[
  treatment == "to_state",
  treatment := "IK1"
]

plot_dt[
  ,
  treatment := factor(
    treatment,
    levels = c(
      "Control",
      "IK1"
    )
  )
]

p <- ggplot(
  data = plot_dt,
  aes(
    x = treatment,
    y = N,
    alluvium = comb,
    stratum = state_names
  )
) +
  theme_bw() +
  geom_flow(
    aes(
      fill = state_names
    ),
    width = 0.2
  ) +
  geom_stratum(
    aes(
      stratum = state_names,
      fill = state_names
    ),
    width = 0.2
  ) +
  geom_text(
    stat = "stratum",
    aes(
      label = after_stat(stratum)
    )
  ) +
  scale_fill_manual(
    values = cat_colors
  ) +
  guides(
    fill = "none"
  ) +
  labs(
    x = NULL,
    y = "Number of DCDs"
  )

ggsave(
  file.path(
    outdir,
    "FigureS6E_ChromHMM_alluvial.pdf"
  ),
  p,
  width = 5.8,
  height = 4.75,
  device = cairo_pdf
)

fwrite(
  alluv_dt,
  file.path(
    source_dir,
    "FigureS6E_ChromHMM_state_transitions.tsv"
  ),
  sep = "\t"
)

source_dt <- unique(
  plot_dt[
    ,
    .(
      comb,
      N,
      treatment,
      state,
      state_category = state_names
    )
  ]
)

fwrite(
  source_dt,
  file.path(
    source_dir,
    "FigureS6E_ChromHMM_alluvial_source_data.tsv"
  ),
  sep = "\t"
)

message(
  "SCIDDO regions: ",
  nrow(alluv_dt_all)
)

message(
  "Transition count: ",
  sum(alluv_dt$N)
)

message(
  "Figure written to: ",
  file.path(
    outdir,
    "FigureS6E_ChromHMM_alluvial.pdf"
  )
)
