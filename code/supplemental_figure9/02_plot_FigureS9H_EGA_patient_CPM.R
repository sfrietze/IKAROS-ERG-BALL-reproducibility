suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

counts_file <- "data/rna/patient_cohort/EGA_counts.txt.gz"
metadata_file <- "data/rna/patient_cohort/KimBCRABLdata_IKZF1status_subtype.csv"

figure_dir <- "output/supplemental_figure9/figures"
source_dir <- "output/supplemental_figure9/source_data"

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

genes <- data.table(
  gene_symbol = c("CD34", "SPN", "ITGA6"),
  gene_id = c(
    "ENSG00000174059",
    "ENSG00000197471",
    "ENSG00000091409"
  )
)

counts <- fread(
  counts_file,
  skip = 1,
  check.names = FALSE
)

metadata <- fread(metadata_file)

annotation_cols <- c(
  "Geneid", "Chr", "Start", "End",
  "Strand", "Length"
)

sample_columns <- setdiff(
  names(counts),
  annotation_cols
)

sample_names <- sub(
  "_RNAseq\\.bam$",
  "",
  basename(sample_columns)
)

setnames(
  counts,
  sample_columns,
  sample_names
)

count_matrix <- as.matrix(
  counts[, ..sample_names]
)

storage.mode(count_matrix) <- "numeric"
rownames(count_matrix) <- counts$Geneid

library_sizes <- colSums(count_matrix)

cpm_matrix <- sweep(
  count_matrix,
  2,
  library_sizes,
  "/"
) * 1e6

group_colors <- c(
  "IKZF1-del" = "#61C3C7",
  "WT" = "#294394"
)

all_source <- list()
all_tests <- list()

for (i in seq_len(nrow(genes))) {

  gene <- genes$gene_symbol[i]
  gene_id <- genes$gene_id[i]

  if (!(gene_id %in% rownames(cpm_matrix))) {
    stop("Gene ID absent from EGA counts: ", gene, " ", gene_id)
  }

  gene_data <- data.table(
    sample = sample_names,
    raw_count = as.numeric(count_matrix[gene_id, ]),
    library_size = as.numeric(library_sizes),
    CPM = as.numeric(cpm_matrix[gene_id, ])
  )

  d <- merge(
    metadata,
    gene_data,
    by = "sample"
  )

  d <- d[
    `ikzf1 status` %chin% c(
      "1 copy loss",
      "WT"
    )
  ]

  d[, group := factor(
    fifelse(
      `ikzf1 status` == "1 copy loss",
      "IKZF1-del",
      "WT"
    ),
    levels = c("IKZF1-del", "WT")
  )]

  d[, sample_type := fifelse(
    grepl("-D$", sample),
    "Diagnosis",
    fifelse(
      grepl("-R$", sample),
      "Relapse",
      "Unknown"
    )
  )]

  wt <- wilcox.test(
    CPM ~ group,
    data = d,
    alternative = "two.sided",
    exact = FALSE
  )

  p_label <- paste0(
    "P = ",
    formatC(
      wt$p.value,
      format = "f",
      digits = 3
    )
  )

  ymax <- max(d$CPM, na.rm = TRUE)
  plot_top <- ymax * 1.16

  p <- ggplot(
    d,
    aes(
      x = group,
      y = CPM,
      colour = group
    )
  ) +
    geom_boxplot(
      width = 0.62,
      fill = NA,
      outlier.shape = NA,
      linewidth = 0.8
    ) +
    geom_point(
      position = position_jitter(
        width = 0.035,
        height = 0,
        seed = 2
      ),
      size = 2.2,
      alpha = 0.95
    ) +
    annotate(
      "text",
      x = 1.5,
      y = ymax * 1.08,
      label = p_label,
      size = 3.7
    ) +
    scale_colour_manual(
      values = group_colors
    ) +
    scale_x_discrete(
      labels = c(
        "IKZF1-del" = expression(
          italic(IKZF1)*"-del"
        ),
        "WT" = "WT"
      )
    ) +
    scale_y_continuous(
      limits = c(0, plot_top),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = gene,
      x = NULL,
      y = "CPM"
    ) +
    guides(colour = "none") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "italic",
        size = 15
      ),
      axis.text.x = element_text(
        size = 11,
        colour = "black"
      ),
      axis.text.y = element_text(
        size = 10,
        colour = "black"
      )
    )

  ggsave(
    file.path(
      figure_dir,
      paste0(
        "FigureS9H_",
        gene,
        "_EGA_IKZF1del_vs_WT.pdf"
      )
    ),
    p,
    width = 2.45,
    height = 3.15,
    device = cairo_pdf
  )

  all_source[[gene]] <- d[, .(
    gene = gene,
    sample,
    sample_type,
    ikzf1_status = `ikzf1 status`,
    subtype,
    group,
    raw_count,
    library_size,
    CPM
  )]

  all_tests[[gene]] <- data.table(
    gene = gene,
    gene_id = gene_id,
    n_IKZF1_del = sum(d$group == "IKZF1-del"),
    n_WT = sum(d$group == "WT"),
    median_IKZF1_del = median(d[group == "IKZF1-del", CPM]),
    median_WT = median(d[group == "WT", CPM]),
    wilcoxon_two_sided_p = wt$p.value
  )
}

fwrite(
  rbindlist(all_source),
  file.path(
    source_dir,
    "FigureS9H_CD34_SPN_ITGA6_EGA_sample_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  rbindlist(all_tests),
  file.path(
    source_dir,
    "FigureS9H_CD34_SPN_ITGA6_EGA_statistics.tsv"
  ),
  sep = "\t"
)

print(rbindlist(all_tests))
