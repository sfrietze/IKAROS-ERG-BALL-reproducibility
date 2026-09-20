#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

project_dir <- normalizePath(".", mustWork = TRUE)

data_dir <- file.path(project_dir, "data", "figure7")
outdir <- file.path(project_dir, "output", "figure7")
source_dir <- file.path(outdir, "source_data")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

diff_dt <- as.data.table(
  readRDS(
    file.path(
      data_dir,
      "Figure7B_HiChIP_differential_loops.rds"
    )
  )
)

promoters_gr <- readRDS(
  file.path(
    data_dir,
    "Figure7C_promoters_1kb.rds"
  )
)

rna_df <- fread(
  file.path(
    data_dir,
    "Figure7C_MXP5_DESeq2_results.csv"
  )
)

msig <- fread(
  file.path(
    data_dir,
    "msigdb",
    "MSigDB_2024.1.Hs_C2_H_TERM2GENE.tsv.gz"
  )
)

diff_dt[, distance := abs(start2 - start1)]

diff_dt <- diff_dt[
  PValue < 0.01 &
  distance >= 5e4
]

diff_dt[, loop_id := paste(
  chr1,
  start1,
  end1,
  chr2,
  start2,
  end2,
  sep = "*"
)]

diff_dt[, val_ik1 :=
  IK1_rep1_RawCC +
  IK1_rep2_RawCC
]

diff_dt[, val_ctrl :=
  CTRL_rep1_RawCC +
  CTRL_rep2_RawCC
]

diff_dt[, loop_log2_fc :=
  log2(
    (val_ik1 + 1e-6) /
    (val_ctrl + 1e-6)
  )
]

diff_dt[, loop_status :=
  fifelse(
    loop_log2_fc > 0,
    "Up",
    fifelse(
      loop_log2_fc < 0,
      "Down",
      "NS"
    )
  )
]

anchors_gr <- c(
  GRanges(
    seqnames = diff_dt$chr1,
    ranges = IRanges(
      start = diff_dt$start1,
      end = diff_dt$end1
    ),
    loop_id = diff_dt$loop_id
  ),
  GRanges(
    seqnames = diff_dt$chr2,
    ranges = IRanges(
      start = diff_dt$start2,
      end = diff_dt$end2
    ),
    loop_id = diff_dt$loop_id
  )
)

hits <- findOverlaps(
  anchors_gr,
  promoters_gr,
  ignore.strand = TRUE
)

loop_gene_map <- unique(
  data.table(
    loop_id =
      anchors_gr$loop_id[queryHits(hits)],
    gene =
      promoters_gr$gene_name[subjectHits(hits)]
  )
)

loop_gene_map <- loop_gene_map[
  !is.na(gene) &
  gene != ""
]

gene_loop <- merge(
  loop_gene_map,
  diff_dt[, .(
    loop_id,
    loop_status
  )],
  by = "loop_id"
)

deg_up <- rna_df[
  !is.na(padj) &
  padj < 0.05 &
  log2FoldChange > 1,
  Gene
]

deg_down <- rna_df[
  !is.na(padj) &
  padj < 0.05 &
  log2FoldChange < -1,
  Gene
]

loop_up <- unique(
  gene_loop[
    loop_status == "Up",
    gene
  ]
)

loop_down <- unique(
  gene_loop[
    loop_status == "Down",
    gene
  ]
)

gene_sets <- list(
  "Up|Loop" =
    loop_up,
  "Up|DEG+Loop" =
    intersect(
      loop_up,
      deg_up
    ),
  "Down|Loop" =
    loop_down,
  "Down|DEG+Loop" =
    intersect(
      loop_down,
      deg_down
    )
)

msig_map <- bitr(
  unique(msig$gene_symbol),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

msig_map <- unique(
  as.data.table(msig_map)
)

term2gene <- merge(
  unique(
    msig[, .(
      gs_name,
      gene_symbol
    )]
  ),
  msig_map,
  by.x = "gene_symbol",
  by.y = "SYMBOL"
)[
  ,
  .(
    term = gs_name,
    gene = as.character(ENTREZID)
  )
]

term2gene <- unique(term2gene)

universe <- unique(
  term2gene$gene
)

expected <- c(
  "Up|Loop" = 176L,
  "Up|DEG+Loop" = 23L,
  "Down|Loop" = 421L,
  "Down|DEG+Loop" = 85L
)

enrichment_results <- list()
input_summary <- list()

for (nm in names(gene_sets)) {

  symbols <- unique(
    gene_sets[[nm]]
  )

  mapped <- bitr(
    symbols,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )

  entrez <- intersect(
    unique(
      as.character(
        mapped$ENTREZID
      )
    ),
    universe
  )

  if (length(entrez) != expected[[nm]]) {
    stop(
      nm,
      ": expected ",
      expected[[nm]],
      " MSigDB-represented genes, found ",
      length(entrez)
    )
  }

  parts <- strsplit(
    nm,
    "\\|"
  )[[1]]

  input_summary[[nm]] <- data.table(
    Direction = parts[1],
    Category = parts[2],
    Symbol_count = length(symbols),
    Entrez_in_MSigDB = length(entrez)
  )

  er <- enricher(
    gene = entrez,
    universe = universe,
    TERM2GENE = term2gene,
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    minGSSize = 10,
    maxGSSize = 500
  )

  z <- as.data.table(
    as.data.frame(er)
  )

  if (nrow(z) > 0) {
    z[, Direction := parts[1]]
    z[, Category := parts[2]]
    enrichment_results[[nm]] <- z
  }
}

enrich_dt <- rbindlist(
  enrichment_results,
  fill = TRUE
)

input_dt <- rbindlist(
  input_summary
)

fwrite(
  input_dt,
  file.path(
    source_dir,
    "Figure7D_MSigDB_enrichment_input_counts.tsv"
  ),
  sep = "\t"
)

fwrite(
  enrich_dt,
  file.path(
    source_dir,
    "Figure7D_MSigDB_enrichment_all.tsv"
  ),
  sep = "\t"
)

enrich_dt[
  ,
  GeneRatio_numeric :=
    as.numeric(
      sub("/.*", "", GeneRatio)
    ) /
    as.numeric(
      sub(".*/", "", GeneRatio)
    )
]

display_terms <- data.table(
  Direction = c(
    "Down", "Down", "Down", "Down", "Down", "Down", "Down",
    "Down", "Down", "Down", "Down", "Down", "Down",
    "Up", "Up", "Up",
    "Up", "Up", "Up", "Up"
  ),
  Category = c(
    rep("DEG+Loop", 7),
    rep("Loop", 6),
    rep("DEG+Loop", 3),
    rep("Loop", 4)
  ),
  ID = c(
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "KEGG_HEMATOPOIETIC_CELL_LINEAGE",
    "LENAOUR_DENDRITIC_CELL_MATURATION_DN",
    "REACTOME_SIGNALING_BY_INTERLEUKINS",
    "REACTOME_STAT5_ACTIVATION_DOWNSTREAM_OF_FLT3_ITD_MUTANTS",
    "SENESE_HDAC1_TARGETS_UP",
    "TARTE_PLASMA_CELL_VS_B_LYMPHOCYTE_UP",
    "BENPORATH_MYC_TARGETS_WITH_EBOX",
    "KASLER_HDAC7_TARGETS_1_UP",
    "LEE_DIFFERENTIATING_T_LYMPHOCYTE",
    "REACTOME_SIGNALING_BY_INTERLEUKINS",
    "REACTOME_STAT5_ACTIVATION_DOWNSTREAM_OF_FLT3_ITD_MUTANTS",
    "TONKS_TARGETS_OF_RUNX1_RUNX1T1_FUSION_HSC_DN",
    "ODONNELL_TARGETS_OF_MYC_AND_TFRC_UP",
    "WIERENGA_STAT5A_TARGETS_GROUP2",
    "WIERENGA_STAT5A_TARGETS_UP",
    "HELLER_HDAC_TARGETS_DN",
    "LEE_DIFFERENTIATING_T_LYMPHOCYTE",
    "ODONNELL_TARGETS_OF_MYC_AND_TFRC_UP",
    "TARTE_PLASMA_CELL_VS_B_LYMPHOCYTE_DN"
  )
)

plot_dt <- merge(
  display_terms,
  enrich_dt,
  by = c(
    "Direction",
    "Category",
    "ID"
  ),
  all.x = TRUE
)

stopifnot(
  nrow(plot_dt) == 20,
  all(!is.na(plot_dt$p.adjust))
)

plot_dt[
  ,
  Description := factor(
    Description,
    levels = rev(
      unique(Description)
    )
  )
]

pathway_labels <- c(
  "LEE_DIFFERENTIATING_T_LYMPHOCYTE" =
    "T cell differentiation (Lee)",
  "REACTOME_SIGNALING_BY_INTERLEUKINS" =
    "Interleukin signaling (Reactome)",
  "TARTE_PLASMA_CELL_VS_B_LYMPHOCYTE_UP" =
    "Plasma vs B-lymphocyte (Tarte, Up)",
  "KEGG_HEMATOPOIETIC_CELL_LINEAGE" =
    "Hematopoietic lineage (KEGG)",
  "BENPORATH_MYC_TARGETS_WITH_EBOX" =
    "MYC targets (Benporath)",
  "REACTOME_STAT5_ACTIVATION_DOWNSTREAM_OF_FLT3_ITD_MUTANTS" =
    "STAT5 activation (FLT3-ITD, Reactome)",
  "SENESE_HDAC1_TARGETS_UP" =
    "HDAC1 targets (Senese)",
  "LENAOUR_DENDRITIC_CELL_MATURATION_DN" =
    "Dendritic cell maturation (Lenaour)",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB" =
    "TNFα NFκB signaling (Hallmark)",
  "TONKS_TARGETS_OF_RUNX1_RUNX1T1_FUSION_HSC_DN" =
    "RUNX1 fusion targets (Tonks)",
  "KASLER_HDAC7_TARGETS_1_UP" =
    "HDAC7 targets (Kasler)",
  "ODONNELL_TARGETS_OF_MYC_AND_TFRC_UP" =
    "MYC/TFRC targets (ODonnell)",
  "TARTE_PLASMA_CELL_VS_B_LYMPHOCYTE_DN" =
    "Plasma vs B-lymphocyte (Tarte, Down)",
  "HELLER_HDAC_TARGETS_DN" =
    "HDAC targets (Heller)",
  "WIERENGA_STAT5A_TARGETS_GROUP2" =
    "STAT5A targets (Wierenga, Group2)",
  "WIERENGA_STAT5A_TARGETS_UP" =
    "STAT5A targets (Wierenga, Up)"
)

pathway_order <- c(
  "T cell differentiation (Lee)",
  "Interleukin signaling (Reactome)",
  "Plasma vs B-lymphocyte (Tarte, Up)",
  "Hematopoietic lineage (KEGG)",
  "MYC targets (Benporath)",
  "STAT5 activation (FLT3-ITD, Reactome)",
  "HDAC1 targets (Senese)",
  "Dendritic cell maturation (Lenaour)",
  "TNFα NFκB signaling (Hallmark)",
  "RUNX1 fusion targets (Tonks)",
  "HDAC7 targets (Kasler)",
  "MYC/TFRC targets (ODonnell)",
  "Plasma vs B-lymphocyte (Tarte, Down)",
  "HDAC targets (Heller)",
  "STAT5A targets (Wierenga, Group2)",
  "STAT5A targets (Wierenga, Up)"
)

plot_dt[
  ,
  pathway := unname(pathway_labels[ID])
]

stopifnot(
  all(!is.na(plot_dt$pathway))
)

plot_dt[
  ,
  pathway := factor(
    pathway,
    levels = rev(pathway_order)
  )
]

plot_dt[
  ,
  Category := factor(
    Category,
    levels = c("Loop", "DEG+Loop")
  )
]

plot_dt[
  ,
  Direction := factor(
    Direction,
    levels = c("Down", "Up")
  )
]

plot_dt[
  ,
  minus_log10_padj := -log10(p.adjust)
]

p <- ggplot(
  plot_dt,
  aes(
    x = Category,
    y = pathway
  )
) +
  geom_point(
    aes(
      size = Count,
      color = minus_log10_padj
    )
  ) +
  facet_grid(
    . ~ Direction,
    scales = "fixed"
  ) +
  scale_size_continuous(
    name = "Gene count",
    range = c(2.5, 8)
  ) +
  scale_color_gradientn(
    colours = c(
      "#3B5BA7",
      "#7054A3",
      "#D02B8A",
      "#FF1F3D"
    ),
    name = expression(-log[10]~adj.~p)
  ) +
  labs(
    x = NULL,
    y = "MSigDB Pathway"
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    panel.grid.major = element_line(
      color = "grey90",
      linewidth = 0.5
    ),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(
      fill = "grey90",
      color = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    axis.text.x = element_text(
      size = 10
    ),
    axis.text.y = element_text(
      size = 9
    ),
    axis.title.y = element_text(
      size = 11
    ),
    legend.position = "right",
    legend.box = "vertical",
    panel.spacing.x = unit(
      0.12,
      "lines"
    )
  )

ggsave(
  file.path(
    outdir,
    "Figure7D_MSigDB_pathways.pdf"
  ),
  p,
  width = 8,
  height = 6,
  device = cairo_pdf
)

fwrite(
  plot_dt,
  file.path(
    source_dir,
    "Figure7D_MSigDB_pathways.tsv"
  ),
  sep = "\t"
)
