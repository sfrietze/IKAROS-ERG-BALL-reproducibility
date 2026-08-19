suppressPackageStartupMessages({
  library(IKdata)
  library(data.table)
})

out_file <- paste0(
  "output/supplemental_figure7/source_data/",
  "SFigure7A_CON_reference_HiChIP_loops.tsv"
)

x <- IKdata::hichip.load_interactions()

dt <- as.data.table(
  x$interactions
)

dt <- dt[
  treatment == "GFP" &
    chr1 == "chr8" &
    chr2 == "chr8" &
    s1 >= 127000000 &
    e1 <= 130000000 &
    s2 >= 127000000 &
    e2 <= 130000000
]

dt[
  ,
  loop_id := paste(
    chr1,
    s1,
    e1,
    chr2,
    s2,
    e2,
    sep = ":"
  )
]

out <- dt[
  ,
  .(
    chr1 = first(chr1),
    start1 = first(s1),
    end1 = first(e1),
    chr2 = first(chr2),
    start2 = first(s2),
    end2 = first(e2),
    min_Q = min(`Q-Value_Bias`, na.rm = TRUE),
    max_count = max(cc, na.rm = TRUE),
    n_control_replicates = uniqueN(rep)
  ),
  by = loop_id
]

setorder(
  out,
  start1,
  start2
)

fwrite(
  out,
  out_file,
  sep = "\t"
)

cat(
  "CON reference loops:",
  nrow(out),
  "\n"
)

cat(
  "Supported by both CON replicates:",
  sum(out$n_control_replicates == 2),
  "\n"
)

cat(
  "Output:",
  out_file,
  "\n"
)
