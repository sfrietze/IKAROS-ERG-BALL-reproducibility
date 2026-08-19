suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(ggforce)
  library(STRINGdb)
})

project_dir <- normalizePath(".", mustWork = TRUE)

outdir <- file.path(project_dir, "output", "figure4")
source_dir <- file.path(outdir, "source_data")
data_dir <- file.path(project_dir, "data", "figure4")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

nodes <- tribble(
  ~Protein, ~Functional_group,

  "MSH6", "Chromatin and DNA maintenance",
  "MSH2", "Chromatin and DNA maintenance",
  "SNRPB", "Chromatin and DNA maintenance",
  "WDR70", "Chromatin and DNA maintenance",
  "NPM1", "Chromatin and DNA maintenance",
  "MTA1", "Chromatin and DNA maintenance",
  "HMGB1", "Chromatin and DNA maintenance",
  "CTBP1", "Chromatin and DNA maintenance",
  "SIN3A", "Chromatin and DNA maintenance",
  "PDS5A", "Chromatin and DNA maintenance",
  "SMARCA4", "Chromatin and DNA maintenance",
  "RBM14", "Chromatin and DNA maintenance",
  "SMC1A", "Chromatin and DNA maintenance",
  "TOP2A", "Chromatin and DNA maintenance",
  "SMC4", "Chromatin and DNA maintenance",
  "TOP2B", "Chromatin and DNA maintenance",
  "HDAC1", "Chromatin and DNA maintenance",
  "CHD4", "Chromatin and DNA maintenance",
  "TRIM33", "Chromatin and DNA maintenance",
  "TDP2", "Chromatin and DNA maintenance",
  "NUMA1", "Chromatin and DNA maintenance",
  "TCEA1", "Chromatin and DNA maintenance",
  "NUDT5", "Chromatin and DNA maintenance",
  "HMGB2", "Chromatin and DNA maintenance",
  "MKI67", "Chromatin and DNA maintenance",
  "MMS19", "Chromatin and DNA maintenance",
  "PFN1", "Chromatin and DNA maintenance",
  "PKN1", "Chromatin and DNA maintenance",
  "GCN1L1", "Chromatin and DNA maintenance",
  "PHB", "Chromatin and DNA maintenance",
  "BRCC3", "Chromatin and DNA maintenance",

  "NR3C1", "Transcription factors",
  "SAFB", "Transcription factors",
  "GATAD2A", "Transcription factors",
  "ZNF217", "Transcription factors",
  "GATAD2B", "Transcription factors",
  "ADNP", "Transcription factors",
  "IKZF2", "Transcription factors",
  "IKZF1", "Transcription factors",
  "IKZF3", "Transcription factors",
  "DNMT1", "Transcription factors",
  "ZHX2", "Transcription factors",
  "SAFB2", "Transcription factors",
  "ERG", "Transcription factors",
  "TCF12", "Transcription factors",
  "CHAMP1", "Transcription factors",

  "PRPF6", "RNA binding",
  "PRPF8", "RNA binding",
  "SF3B3", "RNA binding",
  "TARDBP", "RNA binding",
  "CPSF6", "RNA binding",
  "SNRNP200", "RNA binding",
  "HNRNPA2B1", "RNA binding",
  "HNRNPA0", "RNA binding",
  "HNRNPA3", "RNA binding",
  "SNRPD2", "RNA binding",
  "CNOT1", "RNA binding",
  "HNRNPA1", "RNA binding",
  "SND1", "RNA binding",
  "DDX42", "RNA binding",
  "STAU1", "RNA binding",
  "RNMT", "RNA binding",
  "EDC3", "RNA binding",
  "LARP1", "RNA binding",
  "DDX50", "RNA binding",
  "PRRC2C", "RNA binding",

  "IQGAP1", "Signaling",
  "PPP2R1A", "Signaling",
  "YWHAH", "Signaling",
  "TRIM25", "Signaling",
  "PRKDC", "Signaling",
  "MAVS", "Signaling",
  "YWHAB", "Signaling",
  "USP5", "Signaling",
  "PLCG2", "Signaling",
  "YWHAZ", "Signaling",
  "USP9X", "Signaling",
  "YWHAE", "Signaling",
  "TRIM22", "Signaling",
  "BMP2K", "Signaling",
  "SYAP1", "Signaling",
  "ILKAP", "Signaling",
  "SASH3", "Signaling",
  "PAK2", "Signaling",
  "PTK2B", "Signaling",

  "INPP5D", "Metabolism",
  "FASN", "Metabolism",
  "TPI1", "Metabolism",
  "PC", "Metabolism",
  "CAD", "Metabolism",
  "MDH2", "Metabolism",
  "DUT", "Metabolism",
  "ACACA", "Metabolism",
  "GLO1", "Metabolism",
  "FABP5", "Metabolism",
  "ACLY", "Metabolism",
  "TXN", "Metabolism",
  "GSTP1", "Metabolism",
  "MTHFD1L", "Metabolism",
  "GSTP1", "Metabolism",
  "LONP1", "Metabolism",
  "HDLBP", "Metabolism",
  "HPRT1", "Metabolism"
) %>%
  distinct(Protein, .keep_all = TRUE)

module_centers <- tribble(
  ~Functional_group,                    ~cx,   ~cy,   ~radius, ~start_angle,
  "Chromatin and DNA maintenance",     -2.25,  0.95,  0.82,    0.15*pi,
  "Transcription factors",              0.00,  2.05,  0.68,    0.10*pi,
  "RNA binding",                        2.20,  0.90,  0.70,    0.10*pi,
  "Signaling",                          1.85, -1.50,  0.70,    0.10*pi,
  "Metabolism",                        -1.75, -1.50,  0.66,    0.10*pi
)

nodes <- nodes %>%
  left_join(module_centers, by = "Functional_group") %>%
  group_by(Functional_group) %>%
  arrange(Protein, .by_group = TRUE) %>%
  mutate(
    i = row_number(),
    nn = n(),

    theta = start_angle +
      seq(0, 1.82*pi, length.out = nn),

    x = cx + radius * cos(theta),
    y = cy + radius * sin(theta),

    node_size = seq(
      7.0,
      3.5,
      length.out = nn
    )
  ) %>%
  ungroup()

string_edge_file <- file.path(
  data_dir,
  "Figure4B_STRING_edges.tsv"
)

if (!file.exists(string_edge_file)) {

  string_db <- STRINGdb$new(
    version = "12.0",
    species = 9606,
    score_threshold = 400,
    input_directory = file.path(data_dir, "STRINGdb")
  )

  alias_file <- file.path(
    data_dir,
    "STRINGdb",
    "9606.protein.aliases.v12.0.txt.gz"
  )

  aliases <- read_tsv(
    alias_file,
    comment = "#",
    col_names = c("STRING_id", "alias", "source"),
    show_col_types = FALSE
  )

  lookup <- aliases %>%
    filter(alias %in% nodes$Protein) %>%
    mutate(
      preferred = grepl(
        "Ensembl_HGNC_symbol|BioMart_HUGO|BLAST_UniProt_GN",
        source
      )
    ) %>%
    arrange(alias, desc(preferred)) %>%
    distinct(alias, .keep_all = TRUE) %>%
    transmute(
      Protein = alias,
      STRING_id = STRING_id
    )

  message(
    "Mapped ",
    nrow(lookup),
    " of ",
    nrow(nodes),
    " curated proteins to STRING."
  )

  unmapped <- setdiff(nodes$Protein, lookup$Protein)

  if (length(unmapped) > 0) {
    message(
      "Unmapped proteins: ",
      paste(unmapped, collapse = ", ")
    )
  }

  string_interactions <- string_db$get_interactions(
    lookup$STRING_id
  )

  string_edges <- string_interactions %>%
    inner_join(
      lookup,
      by = c("from" = "STRING_id")
    ) %>%
    rename(from_protein = Protein) %>%
    inner_join(
      lookup,
      by = c("to" = "STRING_id")
    ) %>%
    rename(to_protein = Protein) %>%
    transmute(
      from = from_protein,
      to = to_protein,
      STRING_score = combined_score
    ) %>%
    filter(from != to) %>%
    mutate(
      edge_id = if_else(
        from < to,
        paste(from, to, sep = "__"),
        paste(to, from, sep = "__")
      )
    ) %>%
    distinct(edge_id, .keep_all = TRUE) %>%
    select(-edge_id)

  write_tsv(string_edges, string_edge_file)

} else {

  string_edges <- read_tsv(
    string_edge_file,
    show_col_types = FALSE
  )
}

edge_df <- string_edges %>%
  inner_join(
    nodes %>%
      select(
        from = Protein,
        x_from = x,
        y_from = y,
        from_group = Functional_group
      ),
    by = "from"
  ) %>%
  inner_join(
    nodes %>%
      select(
        to = Protein,
        x_to = x,
        y_to = y,
        to_group = Functional_group
      ),
    by = "to"
  ) %>%
  mutate(
    edge_type = if_else(
      from_group == to_group,
      "Within module",
      "Between modules"
    )
  )

within_edges <- edge_df %>%
  filter(edge_type == "Within module")

between_edges <- edge_df %>%
  filter(edge_type == "Between modules")

ikaros_edges <- nodes %>%
  mutate(
    distance = sqrt(x^2 + y^2),

    start_fraction = 0.10,
    end_fraction = pmax(
      0.82,
      1 - (0.055 * node_size / distance)
    ),

    x_start = x * start_fraction,
    y_start = y * start_fraction,
    x_end = x * end_fraction,
    y_end = y * end_fraction
  ) %>%
  transmute(
    Protein,
    x = x_start,
    y = y_start,
    xend = x_end,
    yend = y_end
  )

group_colors <- c(
  "Chromatin and DNA maintenance" = "#35A853",
  "Transcription factors" = "#DF2F8A",
  "RNA binding" = "#4CAFE0",
  "Signaling" = "#FF7043",
  "Metabolism" = "#C5AED6"
)

p <- ggplot() +
  geom_mark_hull(
    data = nodes,
    aes(
      x = x,
      y = y,
      group = Functional_group,
      fill = Functional_group
    ),
    alpha = 0.10,
    expand = unit(4, "mm"),
    concavity = 4,
    color = NA,
    show.legend = FALSE
  ) +
  geom_segment(
    data = ikaros_edges,
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend
    ),
    color = "#AEB8CF",
    linewidth = 0.65,
    alpha = 0.52
  ) +
  geom_segment(
    data = between_edges,
    aes(
      x = x_from,
      y = y_from,
      xend = x_to,
      yend = y_to
    ),
    color = "grey82",
    linewidth = 0.30,
    alpha = 0.40
  ) +
  geom_segment(
    data = within_edges,
    aes(
      x = x_from,
      y = y_from,
      xend = x_to,
      yend = y_to,
      linewidth = STRING_score
    ),
    color = "grey55",
    alpha = 0.65
  ) +
  scale_linewidth_continuous(
    range = c(0.25, 1.4),
    guide = "none"
  ) +
  geom_point(
    data = nodes,
    aes(
      x = x,
      y = y,
      fill = Functional_group,
      size = node_size
    ),
    shape = 21,
    stroke = 1.2,
    color = "white"
  ) +
  scale_size_identity() +
  geom_point(
    aes(x = 0, y = 0),
    shape = 21,
    size = 15,
    stroke = 1.5,
    fill = "grey75",
    color = "white"
  ) +
  geom_text(
    aes(
      x = 0,
      y = 0,
      label = "IKAROS"
    ),
    size = 5.5,
    color = "black"
  ) +
  geom_text_repel(
    data = nodes,
    aes(
      x = x,
      y = y,
      label = Protein
    ),
    size = 3.0,
    color = "black",
    box.padding = 0.18,
    point.padding = 0.12,
    min.segment.length = 0,
    segment.color = "grey55",
    segment.linewidth = 0.25,
    max.overlaps = Inf,
    seed = 123
  ) +
  annotate(
    "text",
    x = -2.25,
    y = 2.00,
    label = "Chromatin and DNA maintenance",
    fontface = "bold",
    size = 5.5
  ) +
  annotate(
    "text",
    x = 0,
    y = 3.00,
    label = "Transcription factors",
    fontface = "bold",
    size = 5.5
  ) +
  annotate(
    "text",
    x = 2.25,
    y = 1.90,
    label = "RNA binding",
    fontface = "bold",
    size = 5.5
  ) +
  annotate(
    "text",
    x = 2.05,
    y = -2.65,
    label = "Signaling",
    fontface = "bold",
    size = 5.5
  ) +
  annotate(
    "text",
    x = -1.85,
    y = -2.65,
    label = "Metabolism",
    fontface = "bold",
    size = 5.5
  ) +
  scale_fill_manual(
    values = group_colors
  ) +
  coord_equal(
    xlim = c(-3.5, 3.5),
    ylim = c(-3.0, 3.35),
    clip = "off"
  ) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(15, 25, 15, 25)
  )

ggsave(
  file.path(outdir, "Figure4B_IKAROS_PPIN.pdf"),
  p,
  width = 10,
  height = 8,
  device = cairo_pdf
)

ggsave(
  file.path(outdir, "Figure4B_IKAROS_PPIN.png"),
  p,
  width = 10,
  height = 8,
  dpi = 600
)

write_tsv(
  nodes %>%
    select(
      Protein,
      Functional_group,
      x,
      y
    ),
  file.path(
    source_dir,
    "Figure4B_IKAROS_PPIN_nodes.tsv"
  )
)

write_tsv(
  edge_df %>%
    select(
      from,
      to,
      STRING_score,
      from_group,
      to_group,
      edge_type
    ),
  file.path(
    source_dir,
    "Figure4B_IKAROS_PPIN_STRING_edges.tsv"
  )
)

write_tsv(
  ikaros_edges %>%
    transmute(
      from = "IKAROS",
      to = Protein,
      edge_type = "TurboID proximity"
    ),
  file.path(
    source_dir,
    "Figure4B_IKAROS_proximity_edges.tsv"
  )
)

message("Figure written to: ", file.path(outdir, "Figure4B_IKAROS_PPIN.pdf"))
message("STRING edges: ", nrow(edge_df))
message("IKAROS proximity spokes: ", nrow(ikaros_edges))
