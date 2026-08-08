#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
})

input_file <- "data/ipa/ipa_upstream_regulators_tf.csv"
output_dir <- "output/supplemental_tables"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

ipa <- fread(input_file)

required <- c(
  "Upstream Regulator",
  "Molecule Type",
  "Predicted Activation State",
  "Activation z-score",
  "p-value of overlap",
  "Target Molecules in Dataset"
)

missing <- setdiff(required, names(ipa))

if (length(missing) > 0) {
  stop("Missing columns: ", paste(missing, collapse = ", "))
}

setorder(ipa, -`Activation z-score`)

tsv_file <- file.path(
  output_dir,
  "Table_S4_IPA_upstream_regulators.tsv"
)

xlsx_file <- file.path(
  output_dir,
  "Table_S4_IPA_upstream_regulators.xlsx"
)

fwrite(
  ipa,
  tsv_file,
  sep = "\t",
  na = "NA"
)

legend <- paste(
  "Table S4. Upstream regulator analysis from differential expression",
  "analysis results comparing IK1 vs control in MXP5 and PDX2 cells.",
  "Predicted transcriptional regulators based on differentially expressed",
  "genes (IK1 vs Control) generated using Ingenuity Pathway Analysis."
)

wb <- createWorkbook()

addWorksheet(wb, "Legend")
writeData(wb, "Legend", legend, startRow = 1, startCol = 1)
setColWidths(wb, "Legend", cols = 1, widths = 120)
setRowHeights(wb, "Legend", rows = 1, heights = 45)
addStyle(
  wb,
  "Legend",
  createStyle(wrapText = TRUE, valign = "top"),
  rows = 1,
  cols = 1
)

addWorksheet(wb, "IPA upstream regulators")
writeDataTable(
  wb,
  "IPA upstream regulators",
  ipa,
  tableStyle = "TableStyleMedium2"
)

freezePane(
  wb,
  "IPA upstream regulators",
  firstRow = TRUE
)

setColWidths(
  wb,
  "IPA upstream regulators",
  cols = 1:ncol(ipa),
  widths = "auto"
)

setColWidths(
  wb,
  "IPA upstream regulators",
  cols = which(names(ipa) == "Target Molecules in Dataset"),
  widths = 80
)

saveWorkbook(
  wb,
  xlsx_file,
  overwrite = TRUE
)

cat("Table S4 rows:", nrow(ipa), "\n")
cat("Saved:", tsv_file, "\n")
cat("Saved:", xlsx_file, "\n")
