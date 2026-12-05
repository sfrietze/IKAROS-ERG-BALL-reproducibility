suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tibble)
  library(readr)
  library(enrichR)
  library(openxlsx)
})

project_dir <- normalizePath(".", mustWork = TRUE)

input_file <- file.path(
  project_dir,
  "data",
  "figure5",
  "df_wide.rds"
)

supp4_dir <- file.path(
  project_dir,
  "output",
  "supplemental_figure5"
)

source_dir <- file.path(
  supp4_dir,
  "source_data"
)

table_dir <- file.path(
  project_dir,
  "output",
  "supplemental_tables"
)

dir.create(supp4_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(input_file))

df_wide <- readRDS(input_file)

required_cols <- c(
  "name",
  "EV_vs_IK1_p.val",
  "EV_vs_IK1_diff",
  "EV_vs_IK6_p.val",
  "EV_vs_IK6_diff"
)

missing_cols <- setdiff(
  required_cols,
  colnames(df_wide)
)

if (length(missing_cols) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

# Recalculate Benjamini-Hochberg adjusted P values across all
# 665 tested proteins.

df_wide <- df_wide %>%
  mutate(
    EV_vs_IK1_BH = p.adjust(EV_vs_IK1_p.val, method = "BH"),
    EV_vs_IK6_BH = p.adjust(EV_vs_IK6_p.val, method = "BH")
  )

# Significant proximal interactors:
# nominal P < 0.05 and |effect| > 0.58 in either IK1 or IK6 vs EV/NLS.
df_sig <- df_wide %>%
  filter(
    (
      EV_vs_IK1_p.val < 0.05 &
      abs(EV_vs_IK1_diff) > 0.58
    ) |
    (
      EV_vs_IK6_p.val < 0.05 &
      abs(EV_vs_IK6_diff) > 0.58
    )
  ) %>%
  distinct(name, .keep_all = TRUE) %>%
  arrange(name)

sig_proteins <- df_sig %>%
  pull(name) %>%
  na.omit() %>%
  unique()

message(
  "Significant TurboID-associated proteins: ",
  length(sig_proteins)
)

# Positive effects indicate greater abundance with IK1 or IK6
# relative to the NLS/empty-vector control.

df_export <- df_sig %>%
  transmute(
    Protein = name,
    IK1_vs_NLS_effect = -EV_vs_IK1_diff,
    IK1_vs_NLS_nominal_P = EV_vs_IK1_p.val,
    IK1_vs_NLS_BH_adjusted_P = EV_vs_IK1_BH,
    IK6_vs_NLS_effect = -EV_vs_IK6_diff,
    IK6_vs_NLS_nominal_P = EV_vs_IK6_p.val,
    IK6_vs_NLS_BH_adjusted_P = EV_vs_IK6_BH
  )

# Enrichment databases used for Table S8.
dbs <- c(
  "GO_Molecular_Function_2021",
  "Reactome_2022"
)

enrichr_results <- enrichr(
  sig_proteins,
  databases = dbs
)

go_mf <- enrichr_results[["GO_Molecular_Function_2021"]] %>%
  mutate(
    Database = "GO Molecular Function 2021"
  )

reactome <- enrichr_results[["Reactome_2022"]] %>%
  mutate(
    Database = "Reactome 2022"
  )

combined_enrichment <- bind_rows(
  go_mf,
  reactome
) %>%
  arrange(
    Adjusted.P.value
  ) %>%
  dplyr::select(
    Database,
    Term,
    Overlap,
    P.value,
    Adjusted.P.value,
    Odds.Ratio,
    Combined.Score,
    Genes
  )

# Additional chromatin/metabolic/signaling term subsets retained as
# Figure S4 source material.
chromatin_terms <- combined_enrichment %>%
  filter(
    str_detect(
      Term,
      regex(
        "chromatin|nucleosome|histone|epigen|DNA",
        ignore_case = TRUE
      )
    )
  ) %>%
  arrange(
    Adjusted.P.value
  )

metabolic_signaling_terms <- combined_enrichment %>%
  filter(
    str_detect(
      Term,
      regex(
        "metabol|metabolic|signal|kinase|GTPase",
        ignore_case = TRUE
      )
    )
  ) %>%
  arrange(
    Adjusted.P.value
  )

chromatin_genes <- chromatin_terms$Genes %>%
  paste(collapse = ";") %>%
  str_split(";") %>%
  unlist() %>%
  str_trim()

chromatin_genes <- chromatin_genes[
  !is.na(chromatin_genes) &
  chromatin_genes != ""
] %>%
  unique() %>%
  sort()

# Table S8 source files.
write_tsv(
  df_export,
  file.path(
    table_dir,
    "Table_S8_IKAROS_TurboID_proximal_interactors.tsv"
  )
)

write_tsv(
  combined_enrichment,
  file.path(
    table_dir,
    "Table_S8_IKAROS_TurboID_functional_enrichment.tsv"
  )
)

legend <- data.frame(
  Description = c(
    "Table S8. IKAROS proximity interactome and functional enrichment.",
    "Proximal interactors were selected using nominal P < 0.05 and absolute effect > 0.58 in either IK1 versus NLS or IK6 versus NLS.",
    "Positive effects indicate greater abundance with IK1 or IK6 relative to NLS; negative effects indicate lower abundance.",
    "BH-adjusted P values were calculated separately for each comparison across all 665 tested proteins.",
    "Functional enrichment was performed using the 196 selected proteins with Enrichr GO Molecular Function 2021 and Reactome 2022."
  )
)

write.xlsx(
  list(
    Legend = legend,
    Proximal_Interactors = df_export,
    Functional_Enrichment = combined_enrichment
  ),
  file = file.path(
    table_dir,
    "Table_S8_IKAROS_proximity_interactome.xlsx"
  ),
  rowNames = FALSE,
  overwrite = TRUE
)

# Figure S4/source-data exports.
write_tsv(
  chromatin_terms,
  file.path(
    source_dir,
    "FigureS4_TurboID_chromatin_terms.tsv"
  )
)

write_tsv(
  metabolic_signaling_terms,
  file.path(
    source_dir,
    "FigureS4_TurboID_metabolic_signaling_terms.tsv"
  )
)

writeLines(
  chromatin_genes,
  file.path(
    source_dir,
    "FigureS4_TurboID_chromatin_gene_list.txt"
  )
)

saveRDS(
  list(
    significant_interactors = df_sig,
    proximal_interactor_table = df_export,
    enrichment = enrichr_results,
    combined_enrichment = combined_enrichment,
    chromatin_terms = chromatin_terms,
    metabolic_signaling_terms = metabolic_signaling_terms,
    chromatin_genes = chromatin_genes
  ),
  file.path(
    supp4_dir,
    "FigureS4_TurboID_enrichment_objects.rds"
  )
)

message(
  "Table S8 and TurboID enrichment completed."
)

message(
  "Interactors: ",
  file.path(
    table_dir,
    "Table_S8_IKAROS_TurboID_proximal_interactors.tsv"
  )
)

message(
  "Workbook: ",
  file.path(
    table_dir,
    "Table_S8_IKAROS_proximity_interactome.xlsx"
  )
)
