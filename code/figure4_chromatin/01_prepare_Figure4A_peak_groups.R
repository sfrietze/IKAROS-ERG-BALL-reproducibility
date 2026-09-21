suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(idr)
})

input_dir <- "data/figure4_chromatin/erg"
output_dir <- "output/figure4_chromatin/peak_groups"
source_dir <- "output/figure4_chromatin/source_data"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

rep1_con <- fread(
  file.path(
    input_dir,
    "CTRL_ERG_rep1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed"
  )
)

rep2_con <- fread(
  file.path(
    input_dir,
    "CTRL_ERG_rep2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed"
  )
)

rep1_ik1 <- fread(
  file.path(
    input_dir,
    "IK1_ERG_rep1.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed"
  )
)

rep2_ik1 <- fread(
  file.path(
    input_dir,
    "IK1_ERG_rep2.Aligned.sortedByCoord.out_macs2_peaks.narrowPeak.bed"
  )
)

make_gr <- function(x) {
  GRanges(
    seqnames = x$V1,
    ranges = IRanges(
      start = x$V2,
      end = x$V3
    ),
    score = as.numeric(x$V5)
  )
}

gr_con_rep1 <- make_gr(rep1_con)
gr_con_rep2 <- make_gr(rep2_con)
gr_ik1_rep1 <- make_gr(rep1_ik1)
gr_ik1_rep2 <- make_gr(rep2_ik1)

overlap_con <- findOverlaps(
  gr_con_rep1,
  gr_con_rep2
)

overlap_ik1 <- findOverlaps(
  gr_ik1_rep1,
  gr_ik1_rep2
)

scores1_con <- mcols(gr_con_rep1)$score[
  queryHits(overlap_con)
]

scores2_con <- mcols(gr_con_rep2)$score[
  subjectHits(overlap_con)
]

scores1_ik1 <- mcols(gr_ik1_rep1)$score[
  queryHits(overlap_ik1)
]

scores2_ik1 <- mcols(gr_ik1_rep2)$score[
  subjectHits(overlap_ik1)
]

idr_con <- est.IDR(
  cbind(
    log10(scores1_con + 1),
    log10(scores2_con + 1)
  ),
  mu = 3,
  sigma = 1,
  rho = 0.9,
  p = 0.5
)

idr_ik1 <- est.IDR(
  cbind(
    log10(scores1_ik1 + 1),
    log10(scores2_ik1 + 1)
  ),
  mu = 3,
  sigma = 1,
  rho = 0.9,
  p = 0.5
)

high_conf_con <- which(
  idr_con$idr <= 0.001
)

high_conf_ik1 <- which(
  idr_ik1$idr <= 0.001
)

gr_erg_con <- gr_con_rep1[
  queryHits(overlap_con)[high_conf_con]
]

gr_erg_ik1 <- gr_ik1_rep1[
  queryHits(overlap_ik1)[high_conf_ik1]
]

shared_olaps <- findOverlaps(
  gr_erg_con,
  gr_erg_ik1
)

shared_con_hits <- unique(
  queryHits(shared_olaps)
)

shared_ik1_hits <- unique(
  subjectHits(shared_olaps)
)

erg_con_specific <- gr_erg_con[
  -queryHits(shared_olaps)
]

erg_ik1_specific <- gr_erg_ik1[
  -subjectHits(shared_olaps)
]

erg_shared <- gr_erg_con[
  queryHits(shared_olaps)
]

erg_shared_unique_con <- gr_erg_con[
  shared_con_hits
]

erg_shared_unique_ik1 <- gr_erg_ik1[
  shared_ik1_hits
]

stopifnot(
  length(gr_erg_con) == 2094L,
  length(gr_erg_ik1) == 1256L,
  length(erg_con_specific) == 996L,
  length(erg_shared) == 1107L,
  length(erg_ik1_specific) == 155L,
  length(erg_shared_unique_con) == 1098L,
  length(erg_shared_unique_ik1) == 1101L
)

write_bed <- function(gr, path) {
  d <- data.table(
    chr = as.character(seqnames(gr)),
    start = start(gr) - 1L,
    end = end(gr)
  )

  fwrite(
    d,
    path,
    sep = "\t",
    col.names = FALSE
  )
}

write_bed(
  erg_con_specific,
  file.path(
    output_dir,
    "ERG_CON_specific.bed"
  )
)

write_bed(
  erg_shared,
  file.path(
    output_dir,
    "ERG_shared_overlap_instances.bed"
  )
)

write_bed(
  erg_shared_unique_con,
  file.path(
    output_dir,
    "ERG_shared_unique_CON_members.bed"
  )
)

write_bed(
  erg_shared_unique_ik1,
  file.path(
    output_dir,
    "ERG_shared_unique_IK1_members.bed"
  )
)

write_bed(
  erg_ik1_specific,
  file.path(
    output_dir,
    "ERG_IK1_specific.bed"
  )
)

counts <- data.table(
  factor = c(
    "ERG",
    "ERG",
    "ERG",
    "ERG",
    "ERG",
    "ERG",
    "ERG"
  ),
  category = c(
    "CON_total",
    "IK1_total",
    "CON_specific",
    "shared_overlap_instances",
    "shared_unique_CON_members",
    "shared_unique_IK1_members",
    "IK1_specific"
  ),
  count = c(
    length(gr_erg_con),
    length(gr_erg_ik1),
    length(erg_con_specific),
    length(erg_shared),
    length(erg_shared_unique_con),
    length(erg_shared_unique_ik1),
    length(erg_ik1_specific)
  )
)

fwrite(
  counts,
  file.path(
    source_dir,
    "Figure4A_ERG_peak_counts.tsv"
  ),
  sep = "\t"
)

print(counts)
