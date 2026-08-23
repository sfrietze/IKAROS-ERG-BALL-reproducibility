#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

integration_file <- paste0(
  "output/figure7/source_data/",
  "Figure7_ERG_CRISPRi_ChIP_gene_integration.tsv.gz"
)

geneset_file <- "data/gsea/sel_gene_sets.rds"

out_dir <- "output/figure7/source_data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

x <- fread(integration_file)

stopifnot(
  all(c(
    "gene_name",
    "log2FoldChange",
    "padj",
    "significant",
    "ERG_bound",
    "ERG_CON_specific"
  ) %in% names(x))
)

gs <- as.data.table(readRDS(geneset_file))

stopifnot(
  all(c("gene_symbol", "gs_name") %in% names(gs))
)

gs <- unique(
  gs[
    !is.na(gene_symbol) &
    gene_symbol != "" &
    !is.na(gs_name) &
    gs_name != "",
    .(
      pathway = gs_name,
      gene_name = gene_symbol
    )
  ]
)

x <- x[
  !is.na(gene_name) &
  gene_name != ""
]

x <- x[
  !duplicated(gene_name)
]

universe <- intersect(
  x$gene_name,
  unique(gs$gene_name)
)

x_u <- x[
  gene_name %in% universe
]

pathways <- split(
  gs$gene_name,
  gs$pathway
)

pathways <- lapply(
  pathways,
  function(z) intersect(unique(z), universe)
)

pathway_sizes <- lengths(pathways)

pathways <- pathways[
  pathway_sizes >= 10 &
  pathway_sizes <= 500
]

test_sets <- list(
  ERG_bound_DEGs = x_u[
    significant == TRUE &
    ERG_bound == TRUE,
    gene_name
  ],

  ERG_bound_up_DEGs = x_u[
    significant == TRUE &
    ERG_bound == TRUE &
    log2FoldChange > 0,
    gene_name
  ],

  ERG_bound_down_DEGs = x_u[
    significant == TRUE &
    ERG_bound == TRUE &
    log2FoldChange < 0,
    gene_name
  ],

  CON_specific_bound_DEGs = x_u[
    significant == TRUE &
    ERG_CON_specific == TRUE,
    gene_name
  ]
)

test_sets <- lapply(
  test_sets,
  function(z) intersect(unique(z), universe)
)

run_ora <- function(query_genes, analysis_name) {

  query_genes <- unique(query_genes)

  if (length(query_genes) == 0L) {
    return(data.table())
  }

  ans <- rbindlist(
    lapply(
      names(pathways),
      function(pathway_name) {

        pathway_genes <- pathways[[pathway_name]]

        a <- length(
          intersect(
            query_genes,
            pathway_genes
          )
        )

        b <- length(query_genes) - a

        background_nonquery <- setdiff(
          universe,
          query_genes
        )

        c <- length(
          intersect(
            background_nonquery,
            pathway_genes
          )
        )

        d <- length(background_nonquery) - c

        ft <- fisher.test(
          matrix(
            c(a, b, c, d),
            nrow = 2,
            byrow = TRUE
          ),
          alternative = "greater"
        )

        overlap_genes <- sort(
          intersect(
            query_genes,
            pathway_genes
          )
        )

        data.table(
          analysis = analysis_name,
          pathway = pathway_name,
          query_size = length(query_genes),
          pathway_size = length(pathway_genes),
          overlap = a,
          query_fraction = a / length(query_genes),
          pathway_fraction = a / length(pathway_genes),
          odds_ratio = unname(ft$estimate),
          pvalue = ft$p.value,
          overlap_genes = paste(
            overlap_genes,
            collapse = ";"
          )
        )
      }
    ),
    fill = TRUE
  )

  ans[
    ,
    FDR := p.adjust(
      pvalue,
      method = "BH"
    )
  ]

  setorder(
    ans,
    FDR,
    pvalue,
    -overlap
  )

  ans
}

ora <- rbindlist(
  lapply(
    names(test_sets),
    function(nm) {
      run_ora(
        test_sets[[nm]],
        nm
      )
    }
  ),
  fill = TRUE
)

summary_dt <- rbindlist(
  lapply(
    names(test_sets),
    function(nm) {

      z <- ora[
        analysis == nm
      ]

      data.table(
        analysis = nm,
        genes_in_test_set = length(
          test_sets[[nm]]
        ),
        pathways_tested = nrow(z),
        pathways_FDR_0.05 = sum(
          z$FDR < 0.05,
          na.rm = TRUE
        ),
        pathways_FDR_0.10 = sum(
          z$FDR < 0.10,
          na.rm = TRUE
        )
      )
    }
  )
)

query_membership <- rbindlist(
  lapply(
    names(test_sets),
    function(nm) {
      data.table(
        analysis = nm,
        gene_name = sort(
          test_sets[[nm]]
        )
      )
    }
  )
)

universe_dt <- x_u[
  ,
  .(
    gene_name,
    gene_id,
    log2FoldChange,
    padj,
    significant,
    ERG_bound,
    ERG_shared,
    ERG_CON_specific,
    ERG_IK1_specific,
    chip_class
  )
]

fwrite(
  ora,
  file.path(
    out_dir,
    "Figure7_ERG_CRISPRi_direct_target_ORA.tsv"
  ),
  sep = "\t"
)

fwrite(
  ora[
    FDR < 0.05
  ],
  file.path(
    out_dir,
    "Figure7_ERG_CRISPRi_direct_target_ORA_significant.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    out_dir,
    "Figure7_ERG_CRISPRi_direct_target_ORA_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  query_membership,
  file.path(
    out_dir,
    "Figure7_ERG_CRISPRi_direct_target_ORA_gene_sets.tsv"
  ),
  sep = "\t"
)

fwrite(
  universe_dt,
  file.path(
    out_dir,
    "Figure7_ERG_CRISPRi_direct_target_ORA_universe.tsv"
  ),
  sep = "\t"
)

cat("\n===== DIRECT-TARGET ORA SUMMARY =====\n")
print(summary_dt)

cat("\n===== TOP RESULTS =====\n")

print(
  ora[
    ,
    head(.SD, 10),
    by = analysis
  ][
    ,
    .(
      analysis,
      pathway,
      overlap,
      query_size,
      pathway_size,
      odds_ratio,
      pvalue,
      FDR,
      overlap_genes
    )
  ]
)

cat("\n===== SIGNIFICANT PATHWAYS =====\n")

print(
  ora[
    FDR < 0.05,
    .(
      analysis,
      pathway,
      overlap,
      query_size,
      odds_ratio,
      FDR,
      overlap_genes
    )
  ]
)

cat("\nUniverse:", length(universe), "genes\n")

for (nm in names(test_sets)) {
  cat(
    nm,
    ":",
    length(test_sets[[nm]]),
    "genes\n"
  )
}

cat("\nDirect-target ORA complete.\n")
