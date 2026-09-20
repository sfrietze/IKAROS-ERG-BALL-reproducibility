#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

project_dir <- normalizePath(".", mustWork = TRUE)

data_dir <- file.path(
  project_dir,
  "data",
  "figure7"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure7"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

int_dt <- readRDS(
  file.path(
    data_dir,
    "Figure7A_HiChIP_interactions.rds"
  )
) |>
  as.data.table()

anno_dt <- readRDS(
  file.path(
    data_dir,
    "Figure7A_loop_class_annotations.rds"
  )
) |>
  as.data.table()

int_dt[
  ,
  anno_id := gsub(
    " +",
    "_",
    id
  )
]

stopifnot(
  nrow(int_dt) == 477045,
  uniqueN(int_dt$anno_id) == 208991,
  nrow(anno_dt) == 208991,
  all(int_dt$anno_id %in% anno_dt$id)
)

plot_dt <- merge(
  int_dt[
    ,
    .(
      anno_id,
      treatment
    )
  ],
  anno_dt,
  by.x = "anno_id",
  by.y = "id",
  all.x = TRUE,
  sort = FALSE
)

stopifnot(
  !anyNA(plot_dt$class)
)

plot_dt[
  ,
  condition := fifelse(
    treatment == "GFP",
    "CON",
    "IK1"
  )
]

summary_dt <- plot_dt[
  ,
  .N,
  by = .(
    condition,
    class
  )
]

summary_dt[
  ,
  total := sum(N),
  by = condition
]

summary_dt[
  ,
  fraction := N / total
]

summary_dt[
  ,
  percentage := paste0(
    round(
      100 * fraction
    ),
    "%"
  )
]

display_classes <- c(
  "P-P",
  "P-E",
  "E-E",
  "S-P",
  "S-E",
  "Other"
)

plot_summary_dt <- summary_dt[
  class %in% display_classes
]

plot_summary_dt[
  ,
  class := factor(
    class,
    levels = rev(display_classes)
  )
]

plot_summary_dt[
  ,
  condition := factor(
    condition,
    levels = c(
      "CON",
      "IK1"
    )
  )
]

plot_summary_dt[
  ,
  condition_label := paste0(
    condition,
    "\nn = ",
    format(
      total,
      big.mark = ","
    )
  )
]

p <- ggplot(
  plot_summary_dt,
  aes(
    x = fraction,
    y = class
  )
) +
  geom_col(
    fill = "#BBBBBB",
    width = 0.7
  ) +
  geom_text(
    aes(
      label = percentage
    ),
    hjust = -0.1,
    size = 3
  ) +
  facet_wrap(
    ~condition_label,
    nrow = 1
  ) +
  scale_x_continuous(
    labels = function(x) x * 100,
    expand = expansion(
      mult = c(
        0,
        0.08
      )
    )
  ) +
  labs(
    x = "Percentage of Loops (%)",
    y = "Loop Class"
  ) +
  theme_minimal(
    base_size = 12
  ) +
  theme(
    legend.position = "none",
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    axis.text = element_text(
      color = "black"
    ),
    axis.title = element_text(
      color = "black",
      face = "bold"
    ),
    axis.line = element_line(
      color = "black"
    ),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.ticks = element_line(
      color = "black"
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7A_H3K27ac_HiChIP_loop_classes.pdf"
  ),
  p,
  width = 5.5,
  height = 4,
  device = cairo_pdf
)

fwrite(
  summary_dt[
    order(
      condition,
      -fraction
    )
  ],
  file.path(
    source_dir,
    "Figure7A_H3K27ac_HiChIP_loop_class_percentages.tsv"
  ),
  sep = "\t"
)

message(
  "CON loops: ",
  summary_dt[
    condition == "CON",
    unique(total)
  ]
)

message(
  "IK1 loops: ",
  summary_dt[
    condition == "IK1",
    unique(total)
  ]
)

message(
  "Figure written to: ",
  file.path(
    outdir,
    "Figure7A_H3K27ac_HiChIP_loop_classes.pdf"
  )
)
