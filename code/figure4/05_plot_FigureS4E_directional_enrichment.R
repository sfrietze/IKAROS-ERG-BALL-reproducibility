suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(readr)
  library(enrichR)
})

project_dir <- normalizePath(".", mustWork = TRUE)

input_file <- file.path(
  project_dir,
  "output",
  "supplemental_figure4",
  "source_data",
  "FigureS4D_IK1_vs_IK6_volcano_source_data.tsv"
)

outdir <- file.path(
  project_dir,
  "output",
  "supplemental_figure4"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Missing S4D source data: ", input_file)
}

volcano_df <- read_tsv(
  input_file,
  show_col_types = FALSE
)

required_cols <- c(
  "Protein",
  "Nominal_class",
  "IK1_minus_IK6",
  "Nominal_P_value"
)

missing_cols <- setdiff(
  required_cols,
  colnames(volcano_df)
)

if (length(missing_cols) > 0) {
  stop(
    "Missing required S4D columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

ik1_genes <- volcano_df %>%
  filter(
    Nominal_class == "Higher in IK1"
  ) %>%
  pull(Protein) %>%
  unique() %>%
  na.omit()

ik6_genes <- volcano_df %>%
  filter(
    Nominal_class == "Higher in IK6"
  ) %>%
  pull(Protein) %>%
  unique() %>%
  na.omit()

message("Higher in IK1: ", length(ik1_genes))
message("Higher in IK6: ", length(ik6_genes))

if (length(ik1_genes) != 20) {
  warning(
    "Expected 20 IK1-biased proteins, found ",
    length(ik1_genes)
  )
}

if (length(ik6_genes) != 48) {
  warning(
    "Expected 48 IK6-biased proteins, found ",
    length(ik6_genes)
  )
}

databases <- c(
  "GO_Biological_Process_2021",
  "GO_Molecular_Function_2021",
  "Reactome_2022"
)

run_enrichment <- function(
  genes,
  direction
) {

  result <- enrichr(
    genes,
    databases
  )

  bind_rows(
    result[["GO_Biological_Process_2021"]] %>%
      mutate(
        Database = "GO biological process"
      ),

    result[["GO_Molecular_Function_2021"]] %>%
      mutate(
        Database = "GO molecular function"
      ),

    result[["Reactome_2022"]] %>%
      mutate(
        Database = "Reactome"
      )
  ) %>%
    mutate(
      Direction = direction,

      Gene_count = as.numeric(
        str_extract(
          Overlap,
          "^[0-9]+"
        )
      ),

      minus_log10_FDR = -log10(
        pmax(
          Adjusted.P.value,
          .Machine$double.xmin
        )
      ),

      Term_clean = Term %>%
        str_remove(
          "\\s*\\(GO:[0-9]+\\)$"
        ) %>%
        str_remove(
          "\\s+R-HSA-[0-9]+$"
        )
    )
}

enrichment_all <- bind_rows(
  run_enrichment(
    ik1_genes,
    "Higher in IK1"
  ),
  run_enrichment(
    ik6_genes,
    "Higher in IK6"
  )
) %>%
  filter(
    is.finite(minus_log10_FDR),
    Adjusted.P.value < 0.10,
    !str_detect(
      Term_clean,
      regex(
        paste(
          c(
            "disease",
            "infection",
            "viral",
            "SARS",
            "influenza",
            "COVID",
            "generic transcription pathway"
          ),
          collapse = "|"
        ),
        ignore_case = TRUE
      )
    )
  )

remove_redundant_terms <- function(
  x
) {

  if (nrow(x) == 0) {
    return(x)
  }

  x <- x %>%
    arrange(
      Adjusted.P.value
    ) %>%
    mutate(
      gene_set = str_split(
        Genes,
        ";"
      )
    )

  keep <- logical(
    nrow(x)
  )

  accepted_sets <- list()

  for (i in seq_len(nrow(x))) {

    current_set <- unique(
      str_trim(
        unlist(
          x$gene_set[[i]]
        )
      )
    )

    redundant <- FALSE

    if (length(accepted_sets) > 0) {

      overlaps <- vapply(
        accepted_sets,
        function(previous_set) {

          length(
            intersect(
              current_set,
              previous_set
            )
          ) /
            length(
              union(
                current_set,
                previous_set
              )
            )
        },
        numeric(1)
      )

      redundant <- any(
        overlaps >= 0.50
      )
    }

    if (!redundant) {

      keep[i] <- TRUE

      accepted_sets[[
        length(accepted_sets) + 1
      ]] <- current_set
    }
  }

  x[
    keep,
    ,
    drop = FALSE
  ]
}

plot_df <- enrichment_all %>%
  group_by(
    Direction
  ) %>%
  group_modify(
    ~remove_redundant_terms(.x)
  ) %>%
  ungroup() %>%
  group_by(
    Direction
  ) %>%
  slice_min(
    order_by = Adjusted.P.value,
    n = 6,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  mutate(
    Protein_label = str_split(
      Genes,
      ";"
    ) |>
      lapply(
        function(x) {
          paste(
            unique(
              str_trim(x)
            ),
            collapse = ", "
          )
        }
      ) |>
      unlist(),

    Protein_label = str_wrap(
      Protein_label,
      width = 58
    ),

    Direction = factor(
      Direction,
      levels = c(
        "Higher in IK1",
        "Higher in IK6"
      )
    )
  )

direction_colors <- c(
  "Higher in IK1" = "#1F4E79",
  "Higher in IK6" = "#B2182B"
)

p <- ggplot(
  plot_df,
  aes(
    x = minus_log10_FDR,
    y = reorder(
      Term_clean,
      minus_log10_FDR
    ),
    fill = Direction
  )
) +
  geom_col(
    width = 0.72
  ) +
  geom_text(
    aes(
      x = 0.10,
      label = Protein_label
    ),
    hjust = 0,
    color = "black",
    size = 2.7,
    lineheight = 0.9
  ) +
  facet_grid(
    Direction ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_fill_manual(
    values = direction_colors
  ) +
  scale_x_continuous(
    expand = expansion(
      mult = c(
        0,
        0.15
      )
    )
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_text(
      size = 9
    ),
    strip.background = element_blank(),
    strip.text.y = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "none",
    panel.spacing.y = unit(
      1,
      "lines"
    )
  ) +
  labs(
    x = expression(
      -log[10](
        "adjusted P-value"
      )
    )
  )

ggsave(
  file.path(
    outdir,
    "FigureS4E_IK1_IK6_directional_enrichment.pdf"
  ),
  p,
  width = 10,
  height = 7,
  units = "in",
  device = cairo_pdf
)

ggsave(
  file.path(
    outdir,
    "FigureS4E_IK1_IK6_directional_enrichment.png"
  ),
  p,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600
)

write_tsv(
  enrichment_all %>%
    select(
      Direction,
      Database,
      Term,
      Overlap,
      Adjusted.P.value,
      Genes
    ),
  file.path(
    source_dir,
    "FigureS4E_IK1_IK6_directional_enrichment_all.tsv"
  )
)

write_tsv(
  plot_df %>%
    select(
      Direction,
      Database,
      Term,
      Term_clean,
      Overlap,
      Gene_count,
      Adjusted.P.value,
      Genes
    ),
  file.path(
    source_dir,
    "FigureS4E_IK1_IK6_directional_enrichment_plotted.tsv"
  )
)

write_tsv(
  bind_rows(
    tibble(
      Protein = ik1_genes,
      Direction = "Higher in IK1"
    ),
    tibble(
      Protein = ik6_genes,
      Direction = "Higher in IK6"
    )
  ),
  file.path(
    source_dir,
    "FigureS4E_IK1_IK6_directional_gene_lists.tsv"
  )
)

message(
  "Figure written to: ",
  file.path(
    outdir,
    "FigureS4E_IK1_IK6_directional_enrichment.pdf"
  )
)
