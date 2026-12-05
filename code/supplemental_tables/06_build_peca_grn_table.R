#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
})

degree_file <- paste0(
  "output/figure1/source_data/",
  "Figure1F_induction_mean_degree.tsv"
)

target_degree_file <- paste0(
  "output/figure1/source_data/",
  "Figure1H_mean_target_degree.tsv"
)

edge_file <- paste0(
  "output/supplemental_figure1/source_data/",
  "FigureS1H_classified_TF_target_edges.tsv.gz"
)

output_file <- paste0(
  "output/supplemental_tables/",
  "Table_S6_PECA_GRN.xlsx"
)

required_files <- c(
  degree_file,
  target_degree_file,
  edge_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop(
    "Missing input files:\n",
    paste(missing_files, collapse = "\n")
  )
}

degree <- fread(degree_file)
target_degree <- fread(target_degree_file)
edges <- fread(edge_file)

expected_degree_columns <- c(
  "TF",
  "CON_mean",
  "IK1_mean",
  "CON_sd",
  "IK1_sd",
  "CON_n",
  "IK1_n",
  "degree_change",
  "absolute_degree_difference"
)

expected_target_columns <- c(
  "TF",
  "CON_mean_target_degree",
  "IK1_mean_target_degree",
  "CON_sd_target_degree",
  "IK1_sd_target_degree",
  "n_cell_lines",
  "target_degree_change",
  "absolute_target_degree_change"
)

expected_edge_columns <- c(
  "TF",
  "TG",
  "corr",
  "Score",
  "edge_class"
)

stopifnot(
  identical(names(degree), expected_degree_columns),
  identical(names(target_degree), expected_target_columns),
  identical(names(edges), expected_edge_columns),
  nrow(target_degree) == 317L,
  nrow(edges) == 19988L
)

legend <- data.table(
  Item = c(
    "Title",
    "Description",
    "Figure 1F degree centrality",
    "Figure 1G target degree",
    "TF-target edges",
    "degree_change",
    "target_degree_change",
    "edge_class",
    "Source: degree centrality",
    "Source: target degree",
    "Source: TF-target edges"
  ),
  Definition = c(
    paste(
      "Table S6. Gene regulatory network analysis",
      "following IK1 induction."
    ),
    paste(
      "Predicted transcription factor-target gene relationships",
      "in control and IK1-induced cells, together with",
      "condition-specific changes in transcription-factor",
      "connectivity."
    ),
    paste(
      "Normalized total degree centrality calculated from",
      "sample-level PECA networks after retaining edges above",
      "each sample's median PECA Score. Values are summarized",
      "across MXP5 and PDX2."
    ),
    paste(
      "Mean number of predicted target genes for each",
      "transcription factor across MXP5 and PDX2."
    ),
    paste(
      "Condition-classified PECA transcription factor-target",
      "gene relationships used for the shared-target analysis."
    ),
    "IK1_mean minus CON_mean.",
    paste(
      "IK1_mean_target_degree minus",
      "CON_mean_target_degree."
    ),
    paste(
      "Classification as CON-specific, Shared,",
      "or IK1-specific."
    ),
    degree_file,
    target_degree_file,
    edge_file
  )
)

dir.create(
  dirname(output_file),
  recursive = TRUE,
  showWarnings = FALSE
)

wb <- createWorkbook()

header_style <- createStyle(
  fontColour = "white",
  fgFill = "#4472C4",
  textDecoration = "bold",
  border = "Bottom"
)

addWorksheet(wb, "Legend")
writeDataTable(
  wb,
  "Legend",
  legend,
  tableName = "TableS6Legend",
  tableStyle = "TableStyleMedium2"
)
setColWidths(wb, "Legend", cols = 1, widths = 28)
setColWidths(wb, "Legend", cols = 2, widths = 100)
addStyle(
  wb,
  "Legend",
  createStyle(wrapText = TRUE, valign = "top"),
  rows = 2:(nrow(legend) + 1L),
  cols = 1:2,
  gridExpand = TRUE
)
freezePane(wb, "Legend", firstRow = TRUE)

add_table_sheet <- function(
    workbook,
    sheet,
    table,
    table_name
) {
  addWorksheet(workbook, sheet)

  writeDataTable(
    workbook,
    sheet,
    table,
    tableName = table_name,
    tableStyle = "TableStyleMedium2"
  )

  freezePane(
    workbook,
    sheet,
    firstRow = TRUE
  )

  addStyle(
    workbook,
    sheet,
    header_style,
    rows = 1,
    cols = seq_len(ncol(table)),
    gridExpand = TRUE
  )

  setColWidths(
    workbook,
    sheet,
    cols = seq_len(ncol(table)),
    widths = 18
  )

  text_columns <- which(
    names(table) %in% c(
      "TF",
      "TG",
      "edge_class"
    )
  )

  if (length(text_columns) > 0L) {
    setColWidths(
      workbook,
      sheet,
      cols = text_columns,
      widths = 22
    )
  }
}

add_table_sheet(
  wb,
  "Figure1F degree",
  degree,
  "TableS6Figure1FDegree"
)

add_table_sheet(
  wb,
  "Figure1G target degree",
  target_degree,
  "TableS6Figure1GTargetDegree"
)

add_table_sheet(
  wb,
  "TF-target edges",
  edges,
  "TableS6TFTargetEdges"
)

saveWorkbook(
  wb,
  output_file,
  overwrite = TRUE
)

cat("Table S6 created successfully\n")
cat("Figure 1F rows:", nrow(degree), "\n")
cat("Figure 1G target-degree rows:", nrow(target_degree), "\n")
cat("TF-target edge rows:", nrow(edges), "\n")
cat("Saved:", output_file, "\n")
