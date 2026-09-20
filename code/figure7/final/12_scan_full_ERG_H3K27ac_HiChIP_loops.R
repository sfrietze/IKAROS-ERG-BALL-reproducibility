#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IKdata)
})

target_gene <- "ERG"

loop_file <- paste0(
  "output/figure7/source_data/",
  "Figure7G_significant_loops_FDR005.tsv"
)

promoter_flank_bp <- 10000L
gene_flank_bp <- 50000L

## ------------------------------------------------------------
## ERG annotation
## ------------------------------------------------------------

ex_all <- IKdata::rna.reference(
  feature.type = "exon"
)

erg_gr <- ex_all[
  !is.na(ex_all$gene_name) &
    ex_all$gene_name == target_gene
]

erg_range <- range(
  erg_gr,
  ignore.strand = TRUE
)

erg_chr <- as.character(
  seqnames(erg_range)
)[1]

erg_start <- start(erg_range)
erg_end <- end(erg_range)

erg_strand <- as.character(
  unique(strand(erg_gr))
)[1]

erg_tss <- if (erg_strand == "-") {
  erg_end
} else {
  erg_start
}

promoter_start <- erg_tss - promoter_flank_bp
promoter_end <- erg_tss + promoter_flank_bp

plot_start <- max(
  1L,
  erg_start - gene_flank_bp
)

plot_end <- erg_end + gene_flank_bp

cat(
  "\n============================================\n",
  "FULL ERG LOCUS\n",
  "============================================\n",
  "Gene: ", erg_chr, ":",
  erg_start, "-", erg_end, "\n",
  "Strand: ", erg_strand, "\n",
  "TSS: ", erg_tss, "\n",
  "Promoter: ",
  promoter_start, "-", promoter_end, "\n",
  "Full scan: ",
  plot_start, "-", plot_end, "\n",
  sep = ""
)

## ------------------------------------------------------------
## Read loops
## ------------------------------------------------------------

loops <- fread(loop_file)

loops[, `:=`(
  x1 = (start1 + end1) / 2,
  x2 = (start2 + end2) / 2
)]

## ------------------------------------------------------------
## Any significant loop touching full ERG gene
## ------------------------------------------------------------

gene_loops <- loops[
  chr1 == erg_chr &
    chr2 == erg_chr &
    (
      (
        end1 >= erg_start &
        start1 <= erg_end
      ) |
      (
        end2 >= erg_start &
        start2 <= erg_end
      )
    )
]

cat(
  "\n============================================\n",
  "ALL SIGNIFICANT LOOPS TOUCHING ERG GENE\n",
  "============================================\n\n"
)

print(
  gene_loops[
    order(direction, start1, start2),
    .(
      start1,
      end1,
      start2,
      end2,
      direction,
      logFC,
      FDR,
      CTRL_rep1_RawCC,
      CTRL_rep2_RawCC,
      IK1_rep1_RawCC,
      IK1_rep2_RawCC
    )
  ]
)

cat("\nSUMMARY:\n")

print(
  gene_loops[
    ,
    .N,
    by = direction
  ]
)

## ------------------------------------------------------------
## Promoter-contacting significant loops
## ------------------------------------------------------------

promoter_loops <- loops[
  chr1 == erg_chr &
    chr2 == erg_chr &
    (
      (
        end1 >= promoter_start &
        start1 <= promoter_end
      ) |
      (
        end2 >= promoter_start &
        start2 <= promoter_end
      )
    )
]

cat(
  "\n============================================\n",
  "SIGNIFICANT LOOPS CONTACTING ERG PROMOTER\n",
  "============================================\n\n"
)

print(
  promoter_loops[
    order(direction, start1, start2),
    .(
      start1,
      end1,
      start2,
      end2,
      direction,
      logFC,
      FDR,
      CTRL_rep1_RawCC,
      CTRL_rep2_RawCC,
      IK1_rep1_RawCC,
      IK1_rep2_RawCC
    )
  ]
)

cat("\nSUMMARY:\n")

print(
  promoter_loops[
    ,
    .N,
    by = direction
  ]
)

## ------------------------------------------------------------
## Loops fully within full plotting interval
## ------------------------------------------------------------

plot_loops <- loops[
  chr1 == erg_chr &
    chr2 == erg_chr &
    start1 <= plot_end &
    end1 >= plot_start &
    start2 <= plot_end &
    end2 >= plot_start
]

cat(
  "\n============================================\n",
  "SIGNIFICANT LOOPS ENTIRELY WITHIN FULL ERG PLOT\n",
  "============================================\n\n"
)

print(
  plot_loops[
    order(direction, start1, start2),
    .(
      start1,
      end1,
      start2,
      end2,
      direction,
      logFC,
      FDR
    )
  ]
)

cat("\nSUMMARY:\n")

print(
  plot_loops[
    ,
    .N,
    by = direction
  ]
)

## ------------------------------------------------------------
## Export
## ------------------------------------------------------------

outdir <- "output/figure7/source_data"

fwrite(
  gene_loops,
  file.path(
    outdir,
    "ERG_full_gene_significant_H3K27ac_HiChIP_loops.tsv"
  ),
  sep = "\t"
)

fwrite(
  promoter_loops,
  file.path(
    outdir,
    "ERG_promoter_significant_H3K27ac_HiChIP_loops_fullscan.tsv"
  ),
  sep = "\t"
)

fwrite(
  plot_loops,
  file.path(
    outdir,
    "ERG_full_plot_significant_H3K27ac_HiChIP_loops.tsv"
  ),
  sep = "\t"
)
