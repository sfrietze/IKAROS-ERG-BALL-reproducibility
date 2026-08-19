suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
})

domains <- fread(
  "output/figure6/source_data/Figure6_differential_interaction_regions_20kb.tsv"
)

tss <- readRDS(
  "data/figure6/Figure6C_TSS.rds"
)

rna <- fread(
  "data/figure6/Figure6C_MXP5_DESeq2_results.csv"
)

tss <- tss[
  !is.na(tss$gene_name) &
  tss$gene_name != ""
]

rna <- rna[
  !is.na(Gene) &
  Gene != ""
]

domain_gr <- GRanges(
  seqnames = domains$chr,
  ranges = IRanges(
    domains$domain_start,
    domains$domain_end
  ),
  domain_id = domains$domain_id
)

hits <- findOverlaps(
  domain_gr,
  tss,
  ignore.strand = TRUE
)

inside <- unique(
  data.table(
    domain_id = domain_gr$domain_id[queryHits(hits)],
    gene = tss$gene_name[subjectHits(hits)],
    relation = "TSS_inside",
    distance_bp = 0L
  )
)

near <- distanceToNearest(
  domain_gr,
  tss,
  ignore.strand = TRUE
)

nearest <- data.table(
  domain_id = domain_gr$domain_id[queryHits(near)],
  gene = tss$gene_name[subjectHits(near)],
  relation = "Nearest_TSS",
  distance_bp = mcols(near)$distance
)

gene_annot <- unique(
  rbindlist(
    list(
      inside,
      nearest
    ),
    use.names = TRUE
  )
)

gene_annot <- merge(
  gene_annot,
  rna[
    ,
    .(
      gene = Gene,
      baseMean,
      RNA_log2FC = log2FoldChange,
      RNA_padj = padj
    )
  ],
  by = "gene",
  all.x = TRUE
)

gene_annot[
  ,
  DEG := !is.na(RNA_padj) &
    RNA_padj < 0.05 &
    abs(RNA_log2FC) > 1
]

inside_summary <- gene_annot[
  relation == "TSS_inside",
  .(
    genes_inside = paste(
      sort(unique(gene)),
      collapse = ","
    ),
    n_genes_inside = uniqueN(gene),
    DEG_genes_inside = paste(
      sort(unique(gene[DEG == TRUE])),
      collapse = ","
    ),
    n_DEG_genes_inside = uniqueN(
      gene[DEG == TRUE]
    )
  ),
  by = domain_id
]

nearest_summary <- gene_annot[
  relation == "Nearest_TSS"
][
  order(domain_id, distance_bp)
][
  ,
  .SD[1],
  by = domain_id
][
  ,
  .(
    domain_id,
    nearest_gene = gene,
    nearest_gene_distance_bp = distance_bp,
    nearest_gene_RNA_log2FC = RNA_log2FC,
    nearest_gene_RNA_padj = RNA_padj
  )
]

out <- merge(
  domains,
  inside_summary,
  by = "domain_id",
  all.x = TRUE
)

out <- merge(
  out,
  nearest_summary,
  by = "domain_id",
  all.x = TRUE
)

out[
  is.na(n_genes_inside),
  n_genes_inside := 0L
]

out[
  is.na(n_DEG_genes_inside),
  n_DEG_genes_inside := 0L
]

setorder(
  out,
  -n_loops,
  -domain_span_bp
)

fwrite(
  gene_annot,
  "output/figure6/source_data/Figure6_differential_region_gene_annotations.tsv",
  sep = "\t"
)

fwrite(
  out,
  "output/figure6/source_data/Figure6_differential_interaction_regions_annotated.tsv",
  sep = "\t"
)

cat("\n=== TOP 20 ANNOTATED REGIONS ===\n")
print(
  out[
    1:min(20, .N),
    .(
      domain_id,
      chr,
      domain_start,
      domain_end,
      n_loops,
      direction_class,
      genes_inside,
      DEG_genes_inside,
      nearest_gene,
      nearest_gene_distance_bp
    )
  ]
)

cat("\n=== CCDC26 REGION ===\n")
print(
  out[
    chr == "chr8" &
    domain_start == 129410000 &
    domain_end == 129690000
  ]
)

cat("\n=== CCND2 NEIGHBORHOOD ===\n")
print(
  out[
    chr == "chr12" &
    domain_end >= 3900000 &
    domain_start <= 4500000
  ]
)
