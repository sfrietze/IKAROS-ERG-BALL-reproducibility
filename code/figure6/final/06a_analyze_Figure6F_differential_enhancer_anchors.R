#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
  library(rtracklayer)
  library(ggplot2)
})

project_dir <- normalizePath(
  ".",
  mustWork = TRUE
)

data_dir <- file.path(
  project_dir,
  "data",
  "figure6"
)

outdir <- file.path(
  project_dir,
  "output",
  "figure6",
  "final"
)

source_dir <- file.path(
  outdir,
  "source_data"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  source_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

diff <- as.data.table(
  readRDS(
    file.path(
      data_dir,
      "Figure6B_HiChIP_differential_loops.rds"
    )
  )
)

cls <- fread(
  file.path(
    project_dir,
    "output",
    "figure6",
    "source_data",
    "Figure6A_H3K27ac_HiChIP_loop_class_assignments.tsv"
  )
)

tss <- readRDS(
  file.path(
    data_dir,
    "Figure6C_TSS.rds"
  )
)

tss_center <- resize(
  tss,
  width = 1,
  fix = "center"
)

promoters <- resize(
  tss_center,
  width = 1001,
  fix = "center"
)

diff <- diff[
  !is.na(FDR) &
  FDR < 0.05
]

diff[
  ,
  loop_id := paste(
    chr1,
    start1,
    end1,
    chr2,
    start2,
    end2,
    sep = "_"
  )
]

class_consensus <- cls[
  ,
  .(
    Class = {
      z <- unique(
        plot_class[
          !is.na(plot_class) &
          plot_class != ""
        ]
      )

      if (length(z) == 1L) {
        z
      } else {
        "Other"
      }
    }
  ),
  by = .(
    chr1,
    start1,
    end1,
    chr2,
    start2,
    end2
  )
]

diff[
  class_consensus,
  on = .(
    chr1,
    start1,
    end1,
    chr2,
    start2,
    end2
  ),
  Class := i.Class
]

diff[
  ,
  loop_direction := fifelse(
    logFC < 0,
    "Loss",
    "Gain"
  )
]

enh_loops <- diff[
  Class %chin% c(
    "P-E",
    "E-E"
  )
]

a1 <- enh_loops[
  ,
  .(
    loop_id,
    loop_direction,
    loop_logFC = logFC,
    loop_FDR = FDR,
    loop_class = Class,
    side = "A",
    chr = chr1,
    start = start1,
    end = end1
  )
]

a2 <- enh_loops[
  ,
  .(
    loop_id,
    loop_direction,
    loop_logFC = logFC,
    loop_FDR = FDR,
    loop_class = Class,
    side = "B",
    chr = chr2,
    start = start2,
    end = end2
  )
]

anchors <- rbind(
  a1,
  a2
)

agr <- GRanges(
  seqnames = anchors$chr,
  ranges = IRanges(
    anchors$start,
    anchors$end
  )
)

prom_hits <- findOverlaps(
  agr,
  promoters,
  ignore.strand = TRUE
)

anchors[
  ,
  promoter_overlap := FALSE
]

anchors[
  unique(queryHits(prom_hits)),
  promoter_overlap := TRUE
]

pe_check <- anchors[
  loop_class == "P-E",
  .(
    n_promoter_anchors = sum(promoter_overlap),
    n_anchors = .N
  ),
  by = loop_id
]

valid_pe <- pe_check[
  n_promoter_anchors == 1 &
  n_anchors == 2,
  loop_id
]

ee_check <- anchors[
  loop_class == "E-E",
  .(
    n_promoter_anchors = sum(promoter_overlap),
    n_anchors = .N
  ),
  by = loop_id
]

valid_ee <- ee_check[
  n_promoter_anchors == 0 &
  n_anchors == 2,
  loop_id
]

enh_anchors <- anchors[
  (
    loop_class == "P-E" &
    loop_id %chin% valid_pe &
    promoter_overlap == FALSE
  ) |
  (
    loop_class == "E-E" &
    loop_id %chin% valid_ee
  )
]

enh_anchors[
  ,
  anchor_id := paste(
    chr,
    start,
    end,
    sep = ":"
  )
]

anchor_summary <- enh_anchors[
  ,
  .(
    n_diff_loops = uniqueN(loop_id),
    n_loss_loops = uniqueN(
      loop_id[
        loop_direction == "Loss"
      ]
    ),
    n_gain_loops = uniqueN(
      loop_id[
        loop_direction == "Gain"
      ]
    ),
    median_loop_logFC = median(
      loop_logFC,
      na.rm = TRUE
    ),
    min_loop_FDR = min(
      loop_FDR,
      na.rm = TRUE
    ),
    has_PE = any(
      loop_class == "P-E"
    ),
    has_EE = any(
      loop_class == "E-E"
    )
  ),
  by = .(
    anchor_id,
    chr,
    start,
    end
  )
]

anchor_summary[
  ,
  anchor_direction := fifelse(
    n_loss_loops > 0 &
    n_gain_loops == 0,
    "Loss",
    fifelse(
      n_gain_loops > 0 &
      n_loss_loops == 0,
      "Gain",
      "Mixed"
    )
  )
]

anchor_gr <- GRanges(
  seqnames = anchor_summary$chr,
  ranges = IRanges(
    anchor_summary$start,
    anchor_summary$end
  )
)

mcols(anchor_gr)$anchor_id <- anchor_summary$anchor_id

dar <- fread(
  file.path(
    project_dir,
    "output",
    "figure3",
    "source_data",
    "Figure3_MXP5_DARs.tsv"
  )
)

dar_gr <- GRanges(
  seqnames = dar$chr,
  ranges = IRanges(
    dar$start,
    dar$end
  )
)

dh <- findOverlaps(
  anchor_gr,
  dar_gr,
  ignore.strand = TRUE
)

dar_map <- data.table(
  anchor_i = queryHits(dh),
  dar_i = subjectHits(dh)
)

if (nrow(dar_map)) {

  dar_map[
    ,
    `:=`(
      anchor_id =
        anchor_summary$anchor_id[
          anchor_i
        ],
      ATAC_log2FC =
        dar$log2FoldChange[
          dar_i
        ],
      ATAC_padj =
        dar$padj[
          dar_i
        ],
      ATAC_regulation =
        dar$regulation[
          dar_i
        ]
    )
  ]

  atac_summary <- dar_map[
    ,
    .(
      n_ATAC_peaks = .N,
      ATAC_log2FC = mean(
        ATAC_log2FC,
        na.rm = TRUE
      ),
      min_ATAC_padj = min(
        ATAC_padj,
        na.rm = TRUE
      ),
      n_ATAC_open = sum(
        ATAC_regulation == "Open",
        na.rm = TRUE
      ),
      n_ATAC_closed = sum(
        ATAC_regulation == "Closed",
        na.rm = TRUE
      )
    ),
    by = anchor_id
  ]

  atac_summary[
    ,
    ATAC_state := fifelse(
      n_ATAC_open > 0 &
      n_ATAC_closed == 0,
      "Open",
      fifelse(
        n_ATAC_closed > 0 &
        n_ATAC_open == 0,
        "Closed",
        fifelse(
          n_ATAC_open > 0 &
          n_ATAC_closed > 0,
          "Mixed",
          "NS"
        )
      )
    )
  ]

  anchor_summary[
    atac_summary,
    on = "anchor_id",
    `:=`(
      n_ATAC_peaks = i.n_ATAC_peaks,
      ATAC_log2FC = i.ATAC_log2FC,
      min_ATAC_padj = i.min_ATAC_padj,
      n_ATAC_open = i.n_ATAC_open,
      n_ATAC_closed = i.n_ATAC_closed,
      ATAC_state = i.ATAC_state
    )
  ]
}

extract_bw_mean <- function(
  bw_file,
  gr
) {

  bw <- BigWigFile(
    bw_file
  )

  z <- import(
    bw,
    which = gr,
    as = "NumericList"
  )

  vapply(
    z,
    function(x) {
      if (!length(x)) {
        return(0)
      }

      mean(
        as.numeric(x),
        na.rm = TRUE
      )
    },
    numeric(1)
  )
}

track_files <- list(
  H3K27ac_CON = c(
    "data/figure6/tracks/H3K27ac_CON.rpkm.bw"
  ),
  H3K27ac_IK1 = c(
    "data/figure6/tracks/H3K27ac_IK1.rpkm.bw"
  ),
  IKAROS_CON = c(
    "data/supplemental_figure3/bigwig/IKAROS_CON_rep1.FE.bw",
    "data/supplemental_figure3/bigwig/IKAROS_CON_rep2.FE.bw"
  ),
  IKAROS_IK1 = c(
    "data/supplemental_figure3/bigwig/IKAROS_IK1_rep1.FE.bw",
    "data/supplemental_figure3/bigwig/IKAROS_IK1_rep2.FE.bw"
  ),
  ERG_CON = c(
    "data/supplemental_figure3/bigwig/ERG_CON_rep1.FE.bw",
    "data/supplemental_figure3/bigwig/ERG_CON_rep2.FE.bw"
  ),
  ERG_IK1 = c(
    "data/supplemental_figure3/bigwig/ERG_IK1_rep1.FE.bw",
    "data/supplemental_figure3/bigwig/ERG_IK1_rep2.FE.bw"
  ),
  CTCF_CON = c(
    "data/figure6/tracks/CTCF_CON_rep1.FE.bw",
    "data/figure6/tracks/CTCF_CON_rep2.FE.bw"
  ),
  CTCF_IK1 = c(
    "data/figure6/tracks/CTCF_IK1_rep1.FE.bw",
    "data/figure6/tracks/CTCF_IK1_rep2.FE.bw"
  )
)

for (nm in names(track_files)) {

  paths <- file.path(
    project_dir,
    track_files[[nm]]
  )

  stopifnot(
    all(file.exists(paths))
  )

  rep_signal <- lapply(
    paths,
    extract_bw_mean,
    gr = anchor_gr
  )

  rep_mat <- do.call(
    cbind,
    rep_signal
  )

  anchor_summary[
    ,
    (nm) := rowMeans(
      rep_mat,
      na.rm = TRUE
    )
  ]
}

for (mark in c(
  "H3K27ac",
  "IKAROS",
  "ERG",
  "CTCF"
)) {

  con_col <- paste0(
    mark,
    "_CON"
  )

  ik1_col <- paste0(
    mark,
    "_IK1"
  )

  delta_col <- paste0(
    mark,
    "_log2delta"
  )

  anchor_summary[
    ,
    (delta_col) :=
      log2(
        get(ik1_col) + 1
      ) -
      log2(
        get(con_col) + 1
      )
  ]
}

signal_long <- melt(
  anchor_summary[
    anchor_direction %chin% c(
      "Loss",
      "Gain"
    )
  ],
  id.vars = c(
    "anchor_id",
    "anchor_direction"
  ),
  measure.vars = c(
    "ATAC_log2FC",
    "H3K27ac_log2delta",
    "IKAROS_log2delta",
    "ERG_log2delta",
    "CTCF_log2delta"
  ),
  variable.name = "feature",
  value.name = "delta"
)

signal_long[
  ,
  feature := factor(
    feature,
    levels = c(
      "ATAC_log2FC",
      "H3K27ac_log2delta",
      "IKAROS_log2delta",
      "ERG_log2delta",
      "CTCF_log2delta"
    ),
    labels = c(
      "ATAC",
      "H3K27ac",
      "IKAROS",
      "ERG",
      "CTCF"
    )
  )
]

signal_long <- signal_long[
  is.finite(delta)
]

stats <- signal_long[
  ,
  {
    loss <- delta[
      anchor_direction == "Loss"
    ]

    gain <- delta[
      anchor_direction == "Gain"
    ]

    wt <- wilcox.test(
      loss,
      gain,
      exact = FALSE
    )

    .(
      n_loss = length(loss),
      n_gain = length(gain),
      median_loss = median(
        loss,
        na.rm = TRUE
      ),
      median_gain = median(
        gain,
        na.rm = TRUE
      ),
      median_difference =
        median(loss, na.rm = TRUE) -
        median(gain, na.rm = TRUE),
      pvalue = wt$p.value
    )
  },
  by = feature
]

stats[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

dar_counts <- anchor_summary[
  anchor_direction %chin% c(
    "Loss",
    "Gain"
  ),
  .N,
  by = .(
    anchor_direction,
    ATAC_state
  )
]

dar_stats <- rbindlist(
  lapply(
    c(
      "Closed",
      "Open"
    ),
    function(state) {

      loss_in <- anchor_summary[
        anchor_direction == "Loss" &
        ATAC_state == state,
        .N
      ]

      gain_in <- anchor_summary[
        anchor_direction == "Gain" &
        ATAC_state == state,
        .N
      ]

      loss_total <- anchor_summary[
        anchor_direction == "Loss",
        .N
      ]

      gain_total <- anchor_summary[
        anchor_direction == "Gain",
        .N
      ]

      ft <- fisher.test(
        matrix(
          c(
            loss_in,
            loss_total - loss_in,
            gain_in,
            gain_total - gain_in
          ),
          nrow = 2,
          byrow = TRUE
        )
      )

      data.table(
        ATAC_state = state,
        loss_n = loss_in,
        loss_total = loss_total,
        loss_percent =
          100 * loss_in / loss_total,
        gain_n = gain_in,
        gain_total = gain_total,
        gain_percent =
          100 * gain_in / gain_total,
        odds_ratio_loss_vs_gain =
          unname(ft$estimate),
        pvalue = ft$p.value
      )
    }
  )
)

dar_stats[
  ,
  FDR := p.adjust(
    pvalue,
    method = "BH"
  )
]

p <- ggplot(
  signal_long,
  aes(
    x = anchor_direction,
    y = delta,
    fill = anchor_direction
  )
) +
  geom_violin(
    scale = "width",
    trim = TRUE,
    linewidth = 0.3
  ) +
  geom_boxplot(
    width = 0.14,
    outlier.shape = NA,
    fill = "white",
    linewidth = 0.35
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.35,
    color = "grey40"
  ) +
  facet_wrap(
    ~feature,
    nrow = 1,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = c(
      "Loss" = "#377EB8",
      "Gain" = "#E41A1C"
    )
  ) +
  labs(
    x = NULL,
    y = "IK1 - CON regulatory signal"
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure6D_differential_enhancer_anchor_regulatory_state.pdf"
  ),
  p,
  width = 9,
  height = 4,
  device = cairo_pdf
)

fwrite(
  anchor_summary,
  file.path(
    source_dir,
    "Figure6D_differential_enhancer_anchor_regulatory_state.tsv"
  ),
  sep = "\t"
)

fwrite(
  signal_long,
  file.path(
    source_dir,
    "Figure6D_differential_enhancer_anchor_signal_long.tsv"
  ),
  sep = "\t"
)

fwrite(
  stats,
  file.path(
    source_dir,
    "Figure6D_differential_enhancer_anchor_statistics.tsv"
  ),
  sep = "\t"
)

fwrite(
  dar_counts,
  file.path(
    source_dir,
    "Figure6D_DAR_counts.tsv"
  ),
  sep = "\t"
)

fwrite(
  dar_stats,
  file.path(
    source_dir,
    "Figure6D_DAR_enrichment_statistics.tsv"
  ),
  sep = "\t"
)

cat("\nDifferential loops:", nrow(diff), "\n")
cat(
  "P-E/E-E differential loops:",
  nrow(enh_loops),
  "\n"
)

cat(
  "P-E loops with exactly one ±500 bp TSS-overlapping anchor:",
  length(valid_pe),
  "/",
  uniqueN(
    anchors[
      loop_class == "P-E"
    ]$loop_id
  ),
  "\n"
)

cat(
  "E-E loops with zero ±500 bp TSS-overlapping anchors:",
  length(valid_ee),
  "/",
  uniqueN(
    anchors[
      loop_class == "E-E"
    ]$loop_id
  ),
  "\n"
)

cat(
  "Unique differential enhancer anchors:",
  nrow(anchor_summary),
  "\n"
)

cat("\nAnchor directions:\n")

print(
  anchor_summary[
    ,
    .N,
    by = anchor_direction
  ][order(-N)]
)

cat("\nRegulatory signal statistics:\n")
print(stats)

cat("\nDAR counts:\n")
print(dar_counts)

cat("\nDAR enrichment statistics:\n")
print(dar_stats)

cat(
  "\nFigure: ",
  file.path(
    outdir,
    "Figure6D_differential_enhancer_anchor_regulatory_state.pdf"
  ),
  "\n",
  sep = ""
)
