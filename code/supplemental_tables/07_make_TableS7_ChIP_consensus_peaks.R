#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
})

output_dir <- "output/supplemental_tables"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

tsv_file <- file.path(
  output_dir,
  "TableS7_ChIP_consensus_peaks.tsv.gz"
)

xlsx_file <- file.path(
  output_dir,
  "Table_S7_ChIP_consensus_peaks.xlsx"
)

files <- data.table(
  factor = c(
    "IKAROS", "IKAROS", "IKAROS",
    "ERG", "ERG", "ERG"
  ),
  overlap_class = c(
    "CON-specific", "shared", "IK1-specific",
    "CON-specific", "shared", "IK1-specific"
  ),
  source_file = c(
    "data/figure4_chromatin/ikaros/IKAROS_CON_specific.bed",
    "data/figure4_chromatin/ikaros/IKAROS_shared.bed",
    "data/figure4_chromatin/ikaros/IKAROS_IK1_specific.bed",
    "output/figure4_chromatin/peak_groups/ERG_CON_specific.bed",
    "output/figure4_chromatin/peak_groups/ERG_shared_overlap_instances.bed",
    "output/figure4_chromatin/peak_groups/ERG_IK1_specific.bed"
  ),
  expected_count = c(
    1228L, 881L, 2253L,
    996L, 1107L, 155L
  )
)

missing_files <- files[!file.exists(source_file), source_file]

if (length(missing_files) > 0L) {
  stop(
    "Missing input files:\n",
    paste(missing_files, collapse = "\n")
  )
}

read_bed_group <- function(
    factor_name,
    class_name,
    path
) {
  dt <- fread(
    path,
    header = FALSE,
    select = 1:3,
    col.names = c("chrom", "start", "end")
  )

  dt[, source_row := .I]

  dt[, `:=`(
    factor = factor_name,
    overlap_class = class_name,
    present_in_CON = class_name %in% c(
      "CON-specific",
      "shared"
    ),
    present_in_IK1 = class_name %in% c(
      "IK1-specific",
      "shared"
    ),
    width = end - start,
    source_file = path
  )]

  if (any(dt$start < 0L) || any(dt$end <= dt$start)) {
    stop("Invalid BED coordinates in: ", path)
  }

  dt[, coordinate_instance := seq_len(.N),
     by = .(chrom, start, end)]

  dt
}

tables <- lapply(
  seq_len(nrow(files)),
  function(i) {
    read_bed_group(
      factor_name = files$factor[i],
      class_name = files$overlap_class[i],
      path = files$source_file[i]
    )
  }
)

table_s7 <- rbindlist(
  tables,
  use.names = TRUE
)

table_s7[, factor_order := match(
  factor,
  c("IKAROS", "ERG")
)]

table_s7[, class_order := match(
  overlap_class,
  c("CON-specific", "shared", "IK1-specific")
)]

setorder(
  table_s7,
  factor_order,
  class_order,
  chrom,
  start,
  end
)

table_s7[, peak_id := sprintf(
  "%s_%s_%06d",
  factor,
  gsub("-", "_", overlap_class),
  seq_len(.N)
), by = .(factor, overlap_class)]

table_s7[, c("factor_order", "class_order") := NULL]

setcolorder(
  table_s7,
  c(
    "factor",
    "overlap_class",
    "peak_id",
    "source_row",
    "coordinate_instance",
    "chrom",
    "start",
    "end",
    "width",
    "present_in_CON",
    "present_in_IK1",
    "source_file"
  )
)

summary_dt <- table_s7[
  ,
  .(count = .N),
  by = .(factor, overlap_class)
]

validation_dt <- merge(
  files[
    ,
    .(
      factor,
      overlap_class,
      expected_count
    )
  ],
  summary_dt,
  by = c("factor", "overlap_class"),
  all = TRUE
)

if (
  any(is.na(validation_dt$count)) ||
  any(validation_dt$count != validation_dt$expected_count)
) {
  print(validation_dt)
  stop("Table S7 counts do not match Figure 4.")
}

fwrite(
  table_s7,
  tsv_file,
  sep = "\t",
  quote = FALSE
)

legend <- paste(
  "Table S7. IKAROS and ERG ChIP-seq consensus peak groups",
  "used in Figure 4.",
  "Coordinates use BED convention: zero-based start and",
  "half-open intervals [start, end).",
  "Shared regions are listed once and marked as present",
  "in both CON and IK1.",
  "Repeated coordinates are retained as distinct source overlap",
  "instances and identified by coordinate_instance.",
  "CON-specific and IK1-specific regions are marked as",
  "present only in the corresponding condition."
)

wb <- createWorkbook()

addWorksheet(wb, "Legend")
writeData(
  wb,
  "Legend",
  legend,
  startRow = 1,
  startCol = 1
)
setColWidths(
  wb,
  "Legend",
  cols = 1,
  widths = 120
)
setRowHeights(
  wb,
  "Legend",
  rows = 1,
  heights = 75
)
addStyle(
  wb,
  "Legend",
  createStyle(
    wrapText = TRUE,
    valign = "top"
  ),
  rows = 1,
  cols = 1
)

addWorksheet(wb, "Summary")
writeDataTable(
  wb,
  "Summary",
  validation_dt,
  tableStyle = "TableStyleMedium2"
)
setColWidths(
  wb,
  "Summary",
  cols = 1:ncol(validation_dt),
  widths = "auto"
)
freezePane(
  wb,
  "Summary",
  firstRow = TRUE
)

addWorksheet(wb, "ChIP consensus peaks")
writeDataTable(
  wb,
  "ChIP consensus peaks",
  table_s7,
  tableStyle = "TableStyleMedium2"
)
freezePane(
  wb,
  "ChIP consensus peaks",
  firstRow = TRUE
)
setColWidths(
  wb,
  "ChIP consensus peaks",
  cols = 1:ncol(table_s7),
  widths = "auto"
)
setColWidths(
  wb,
  "ChIP consensus peaks",
  cols = which(names(table_s7) == "source_file"),
  widths = 65
)

saveWorkbook(
  wb,
  xlsx_file,
  overwrite = TRUE
)

cat("\nTable S7 created successfully\n")
print(validation_dt)
cat("Total source peak-group rows:", nrow(table_s7), "\n")
cat("Saved:", tsv_file, "\n")
cat("Saved:", xlsx_file, "\n")
