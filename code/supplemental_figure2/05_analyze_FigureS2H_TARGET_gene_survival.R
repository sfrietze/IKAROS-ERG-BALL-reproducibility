library(data.table)
library(edgeR)
library(ggplot2)
library(rtracklayer)
library(survival)

target_dir <- "/slipstream/home/joeboyd/R/SF_target_RNAseq"
count_file <- file.path(
  target_dir,
  "TARGET_expression_wide.csv"
)
clinical_file <- file.path(
  target_dir,
  "clinical_merged.survival.csv"
)
gtf_file <- "/slipstream/home/joeboyd/gencode.v35.annotation.gtf.gz"

figure_dir <- "output/supplemental_figure2"
source_dir <- file.path(
  figure_dir,
  "source_data"
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
dir.create(
  source_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

figure7_signature_file <- file.path(
  "output",
  "figure7",
  "final",
  "source_data",
  "Figure7G_79gene_IK1_ERG_threeway_heatmap.tsv"
)

stopifnot(
  file.exists(figure7_signature_file)
)

figure7_signature_dt <- fread(
  figure7_signature_file
)

genes <- figure7_signature_dt[
  IK1_ERG_class == "Concordant down",
  unique(gene_name)
]

genes <- sort(
  genes
)

stopifnot(
  length(genes) == 23
)

cat(
  "\n23-gene IK1-ERG concordant-down signature:\n",
  paste(
    genes,
    collapse = ", "
  ),
  "\n\n"
)

if (!file.exists(count_file)) {
  stop("TARGET count matrix was not found.")
}
if (!file.exists(clinical_file)) {
  stop("TARGET clinical survival file was not found.")
}
if (!file.exists(gtf_file)) {
  stop("GENCODE v35 annotation was not found.")
}

count_dt <- fread(count_file)

sample_dt <- data.table(
  expression_column = names(count_dt)[-1]
)

sample_dt[
  ,
  sample_id := sub(
    "^.*TARGET",
    "TARGET",
    expression_column
  )
]

sample_dt[
  ,
  c(
    "project",
    "tissue_source",
    "participant",
    "sample_code",
    "portion"
  ) := tstrsplit(
    sample_id,
    "-",
    fixed = TRUE,
    keep = 1:5
  )
]

sample_dt[
  ,
  patient_id := paste(
    project,
    tissue_source,
    participant,
    sep = "-"
  )
]

sample_dt[
  ,
  sample_type_code := substr(
    sample_code,
    1,
    2
  )
]

sample_dt <- sample_dt[
  sample_type_code %chin% c(
    "03",
    "09"
  )
]

sample_dt[
  ,
  preferred_type := if (
    "09" %chin% sample_type_code
  ) {
    "09"
  } else {
    "03"
  },
  by = patient_id
]

selected_samples <- sample_dt[
  sample_type_code == preferred_type
]

if (anyDuplicated(selected_samples$expression_column)) {
  stop("Duplicate expression columns were identified.")
}

count_matrix <- as.matrix(
  count_dt[
    ,
    -1,
    with = FALSE
  ]
)

rownames(count_matrix) <- count_dt$gene_id
storage.mode(count_matrix) <- "numeric"

count_matrix <- count_matrix[
  ,
  selected_samples$expression_column,
  drop = FALSE
]

patient_count_matrix <- t(
  rowsum(
    t(count_matrix),
    group = selected_samples$patient_id,
    reorder = FALSE
  )
)

rm(
  count_matrix,
  count_dt
)

dge_all <- DGEList(
  counts = patient_count_matrix
)

keep_genes <- rowSums(
  cpm(dge_all) > 1
) >= 10

dge_filtered <- calcNormFactors(
  dge_all[
    keep_genes,
    ,
    keep.lib.sizes = FALSE
  ],
  method = "TMM"
)

dge_all$samples$norm.factors <-
  dge_filtered$samples$norm.factors

log_cpm <- cpm(
  dge_all,
  log = TRUE,
  prior.count = 1
)

gtf <- import(
  gtf_file,
  feature.type = "gene"
)

gene_map <- unique(
  data.table(
    gene_id = as.character(gtf$gene_id),
    gene_name = as.character(gtf$gene_name)
  )
)

target_map <- gene_map[
  gene_name %chin% genes
]

missing_genes <- setdiff(
  genes,
  target_map$gene_name
)

if (length(missing_genes) > 0) {
  stop(
    paste(
      "Missing genes:",
      paste(
        missing_genes,
        collapse = ", "
      )
    )
  )
}

target_map <- target_map[
  gene_id %chin% rownames(log_cpm)
]

missing_expression <- setdiff(
  genes,
  target_map$gene_name
)

if (length(missing_expression) > 0) {
  stop(
    paste(
      "Genes absent from expression matrix:",
      paste(
        missing_expression,
        collapse = ", "
      )
    )
  )
}

target_map <- target_map[
  order(
    match(
      gene_name,
      genes
    )
  )
]

target_expression <- log_cpm[
  target_map$gene_id,
  ,
  drop = FALSE
]

rownames(target_expression) <- target_map$gene_name

expression_dt <- as.data.table(
  t(target_expression),
  keep.rownames = "patient_id"
)

expression_long <- melt(
  expression_dt,
  id.vars = "patient_id",
  variable.name = "gene",
  value.name = "log2_CPM"
)

expression_long[
  ,
  gene := factor(
    gene,
    levels = genes
  )
]

clinical_dt <- fread(clinical_file)

clinical_dt <- unique(
  clinical_dt[
    tolower(vital_status) %chin% c("alive", "dead") &
      !is.na(days_to_last_follow_up) &
      days_to_last_follow_up > 0,
    .(
      patient_id,
      vital_status,
      days_to_last_follow_up
    )
  ],
  by = "patient_id"
)

clinical_dt[
  ,
  os_event := as.integer(
    tolower(vital_status) == "dead"
  )
]

clinical_dt[
  ,
  os_years :=
    days_to_last_follow_up / 365.25
]

analysis_dt <- merge(
  expression_long,
  clinical_dt,
  by = "patient_id"
)

analysis_dt[
  ,
  expression_z :=
    as.numeric(
      scale(log2_CPM)
    ),
  by = gene
]

fwrite(
  selected_samples,
  file.path(
    source_dir,
    "FigureS2H_TARGET_selected_primary_samples.tsv"
  ),
  sep = "\t"
)

fwrite(
  target_map,
  file.path(
    source_dir,
    "FigureS2H_TARGET_gene_mapping.tsv"
  ),
  sep = "\t"
)

fwrite(
  analysis_dt,
  file.path(
    source_dir,
    "FigureS2H_TARGET_gene_expression_survival.tsv"
  ),
  sep = "\t"
)

cox_results <- rbindlist(
  lapply(
    genes,
    function(selected_gene) {
      gene_dt <- analysis_dt[
        gene == selected_gene
      ]

      fit <- coxph(
        Surv(
          os_years,
          os_event
        ) ~ expression_z,
        data = gene_dt
      )

      coefficient <- coef(fit)[1]
      standard_error <- sqrt(
        diag(
          vcov(fit)
        )
      )[1]

      data.table(
        gene = selected_gene,
        n = nrow(gene_dt),
        deaths = sum(gene_dt$os_event),
        hazard_ratio = exp(coefficient),
        confidence_low = exp(
          coefficient -
            1.96 * standard_error
        ),
        confidence_high = exp(
          coefficient +
            1.96 * standard_error
        ),
        p_value = summary(fit)$coefficients[
          1,
          "Pr(>|z|)"
        ]
      )
    }
  )
)

cox_results[
  ,
  fdr_BH := p.adjust(
    p_value,
    method = "BH"
  )
]

cox_results[
  ,
  gene := factor(
    gene,
    levels = rev(genes)
  )
]

fwrite(
  cox_results,
  file.path(
    source_dir,
    "FigureS2H_TARGET_continuous_Cox_results.tsv"
  ),
  sep = "\t"
)

expression_summary <- analysis_dt[
  ,
  .(
    n = .N,
    mean_log2_CPM = mean(log2_CPM),
    sd_log2_CPM = sd(log2_CPM),
    median_log2_CPM = median(log2_CPM),
    min_log2_CPM = min(log2_CPM),
    max_log2_CPM = max(log2_CPM)
  ),
  by = gene
]

fwrite(
  expression_summary,
  file.path(
    source_dir,
    "FigureS2H_TARGET_expression_summary.tsv"
  ),
  sep = "\t"
)

p_expression <- ggplot(
  analysis_dt,
  aes(
    x = gene,
    y = log2_CPM
  )
) +
  geom_boxplot(
    width = 0.58,
    linewidth = 0.45,
    outlier.shape = NA,
    fill = "white",
    color = "#555555"
  ) +
  geom_point(
    position = position_jitter(
      width = 0.13,
      height = 0,
      seed = 12
    ),
    shape = 16,
    size = 0.45,
    alpha = 0.35,
    color = "#555555"
  ) +
  labs(
    x = NULL,
    y = expression(
      "Expression (log"[2] * " CPM)"
    ),
    title = "TARGET-ALL"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.line = element_line(
      linewidth = 0.55,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.45,
      color = "black"
    ),
    axis.text = element_text(
      size = 7,
      color = "black"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    axis.title.y = element_text(
      size = 8,
      margin = margin(r = 3)
    ),
    plot.title = element_text(
      size = 9,
      hjust = 0.5
    ),
    plot.margin = margin(
      3,
      3,
      2,
      3
    )
  )

ggsave(
  file.path(
    figure_dir,
    "FigureS2H_TARGET_gene_expression.pdf"
  ),
  p_expression,
  width = 3.25,
  height = 2.35,
  units = "in",
  device = cairo_pdf
)

cox_plot_dt <- copy(
  cox_results
)

cox_plot_dt[
  ,
  significance := ifelse(
    fdr_BH < 0.05,
    "FDR < 0.05",
    "Not significant"
  )
]

p_forest <- ggplot(
  cox_plot_dt,
  aes(
    x = hazard_ratio,
    y = gene
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.4,
    color = "#777777"
  ) +
  geom_segment(
    aes(
      x = confidence_low,
      xend = confidence_high,
      y = gene,
      yend = gene
    ),
    linewidth = 0.55,
    color = "black"
  ) +
  geom_point(
    aes(
      fill = significance
    ),
    shape = 21,
    size = 2,
    stroke = 0.45,
    color = "black"
  ) +
  scale_fill_manual(
    values = c(
      "FDR < 0.05" = "#8FD3E3",
      "Not significant" = "white"
    )
  ) +
  scale_x_log10() +
  labs(
    x = "Hazard ratio per 1-SD increase",
    y = NULL,
    title = "Overall survival"
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.line = element_line(
      linewidth = 0.55,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.45,
      color = "black"
    ),
    axis.text = element_text(
      size = 7,
      color = "black"
    ),
    axis.title.x = element_text(
      size = 8,
      margin = margin(t = 3)
    ),
    plot.title = element_text(
      size = 9,
      hjust = 0.5
    ),
    plot.margin = margin(
      3,
      3,
      2,
      3
    ),
    legend.position = "none"
  )

ggsave(
  file.path(
    figure_dir,
    "FigureS2H_TARGET_continuous_Cox_forest.pdf"
  ),
  p_forest,
  width = 3.2,
  height = 5.2,
  units = "in",
  device = cairo_pdf
)

for (selected_gene in genes) {
  gene_dt <- copy(
    analysis_dt[
      gene == selected_gene
    ]
  )

  expression_median <- median(
    gene_dt$log2_CPM
  )

  gene_dt[
    ,
    expression_group := factor(
      ifelse(
        log2_CPM > expression_median,
        "High",
        "Low"
      ),
      levels = c(
        "Low",
        "High"
      )
    )
  ]

  surv_fit <- survfit(
    Surv(
      os_years,
      os_event
    ) ~ expression_group,
    data = gene_dt
  )

  surv_summary <- summary(
    surv_fit
  )

  km_dt <- data.table(
    time = surv_summary$time,
    survival = surv_summary$surv,
    confidence_low = surv_summary$lower,
    confidence_high = surv_summary$upper,
    n_risk = surv_summary$n.risk,
    n_event = surv_summary$n.event,
    n_censor = surv_summary$n.censor,
    expression_group = sub(
      "^expression_group=",
      "",
      surv_summary$strata
    )
  )

  initial_dt <- data.table(
    time = 0,
    survival = 1,
    confidence_low = 1,
    confidence_high = 1,
    n_risk = as.integer(
      table(
        gene_dt$expression_group
      )
    ),
    n_event = 0,
    n_censor = 0,
    expression_group = levels(
      gene_dt$expression_group
    )
  )

  km_dt <- rbind(
    initial_dt,
    km_dt,
    fill = TRUE
  )

  km_dt[
    ,
    expression_group := factor(
      expression_group,
      levels = c(
        "Low",
        "High"
      )
    )
  ]

  logrank <- survdiff(
    Surv(
      os_years,
      os_event
    ) ~ expression_group,
    data = gene_dt
  )

  logrank_p <- pchisq(
    logrank$chisq,
    df = length(logrank$n) - 1,
    lower.tail = FALSE
  )

  logrank_label <- if (
    logrank_p < 0.001
  ) {
    "P < 0.001"
  } else {
    paste0(
      "P = ",
      formatC(
        logrank_p,
        format = "f",
        digits = 3
      )
    )
  }

  p_km <- ggplot(
    km_dt,
    aes(
      x = time,
      y = survival,
      color = expression_group
    )
  ) +
    geom_ribbon(
      aes(
        ymin = confidence_low,
        ymax = confidence_high,
        fill = expression_group
      ),
      alpha = 0.12,
      color = NA,
      show.legend = FALSE
    ) +
    geom_step(
      linewidth = 0.65
    ) +
    scale_color_manual(
      values = c(
        "Low" = "#777777",
        "High" = "#54BFC7"
      ),
      labels = c(
        "Low expression",
        "High expression"
      )
    ) +
    scale_fill_manual(
      values = c(
        "Low" = "#777777",
        "High" = "#54BFC7"
      )
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(
        0,
        1,
        by = 0.25
      ),
      expand = expansion(
        mult = c(0, 0)
      )
    ) +
    scale_x_continuous(
      limits = c(
        0,
        max(
          gene_dt$os_years
        )
      ),
      breaks = scales::breaks_pretty(
        n = 5
      ),
      expand = expansion(
        mult = c(0, 0.02)
      )
    ) +
    annotate(
      "text",
      x = Inf,
      y = 0.08,
      label = logrank_label,
      hjust = 1.1,
      size = 2.4
    ) +
    labs(
      x = "Time (years)",
      y = "Overall survival",
      title = bquote(
        italic(.(selected_gene))
      ),
      color = NULL
    ) +
    theme_classic(base_size = 8) +
    theme(
      axis.line = element_line(
        linewidth = 0.55,
        color = "black"
      ),
      axis.ticks = element_line(
        linewidth = 0.45,
        color = "black"
      ),
      axis.text = element_text(
        size = 7,
        color = "black"
      ),
      axis.title = element_text(
        size = 8
      ),
      plot.title = element_text(
        size = 9,
        hjust = 0.5
      ),
      plot.margin = margin(
        3,
        3,
        2,
        3
      ),
      legend.position = "top",
      legend.text = element_text(
        size = 6.5
      ),
      legend.key.width = grid::unit(
        7,
        "mm"
      )
    )

  ggsave(
    file.path(
      figure_dir,
      paste0(
        "FigureS2H_TARGET_",
        selected_gene,
        "_overall_survival.pdf"
      )
    ),
    p_km,
    width = 2.25,
    height = 2.2,
    units = "in",
    device = cairo_pdf
  )
}

signature_wide <- dcast(
analysis_dt[
gene %chin% genes
],
patient_id + os_years + os_event ~ gene,
value.var = "log2_CPM"
)

signature_matrix <- as.matrix(
signature_wide[
,
..genes
]
)

signature_matrix_z <- scale(signature_matrix)

signature_wide[
,
signature_score := rowMeans(
signature_matrix_z,
na.rm = FALSE
)
]

signature_wide <- signature_wide[
is.finite(signature_score) &
is.finite(os_years) &
is.finite(os_event)
]

# Standardize the composite score so the Cox HR is per 1 SD.
signature_wide[
,
signature_score_1SD := as.numeric(scale(signature_score))
]

# TARGET signature sanity checks.
stopifnot(
  length(genes) == 23L,
  uniqueN(genes) == 23L,
  identical(colnames(signature_matrix), genes),
  !anyNA(signature_matrix),
  !anyDuplicated(signature_wide$patient_id),
  all(signature_wide$os_event %in% c(0L, 1L)),
  all(signature_wide$os_years > 0),
  !anyNA(signature_wide$signature_score_1SD)
)

signature_expression_z_wide <- dcast(
  analysis_dt[
    patient_id %chin% signature_wide$patient_id &
      gene %chin% genes
  ],
  patient_id ~ gene,
  value.var = "expression_z"
)

signature_expression_z_wide[
,
signature_score_from_long := rowMeans(.SD),
.SDcols = genes
]

score_check <- merge(
  signature_wide[, .(patient_id, signature_score)],
  signature_expression_z_wide[
    ,
    .(patient_id, signature_score_from_long)
  ],
  by = "patient_id"
)

score_max_difference <- max(
  abs(
    score_check$signature_score -
      score_check$signature_score_from_long
  )
)

cat("\nTARGET 23-gene signature audit:\n")
cat("Genes:", length(genes), "\n")
cat("Patients:", nrow(signature_wide), "\n")
cat("Events:", sum(signature_wide$os_event), "\n")
cat("Duplicate patients:", anyDuplicated(signature_wide$patient_id), "\n")
cat("Matrix NA values:", sum(is.na(signature_matrix)), "\n")
cat("Follow-up range, years:",
    paste(range(signature_wide$os_years), collapse = " to "), "\n")
cat("Raw score range:",
    paste(range(signature_wide$signature_score), collapse = " to "), "\n")
cat("Raw score SD:", sd(signature_wide$signature_score), "\n")
cat("Patients beyond |4 SD|:",
    sum(abs(signature_wide$signature_score_1SD) > 4), "\n")
cat("Maximum score-method difference:", score_max_difference, "\n")

stopifnot(score_max_difference < 1e-10)

signature_fit <- coxph(
Surv(
os_years,
os_event
) ~ signature_score_1SD,
data = signature_wide
)

signature_fit_summary <- summary(
signature_fit
)

signature_ph <- cox.zph(signature_fit)
cat("\nProportional-hazards test:\n")
print(signature_ph)

signature_ph_dt <- data.table(
  term = rownames(signature_ph$table),
  signature_ph$table
)

fwrite(
  signature_ph_dt,
  "output/supplemental_figure2/source_data/FigureS2H_TARGET_23gene_signature_PH_test.tsv",
  sep = "\t"
)

signature_hr <- unname(
signature_fit_summary$coefficients[
"signature_score_1SD",
"exp(coef)"
]
)

signature_p <- unname(
signature_fit_summary$coefficients[
"signature_score_1SD",
"Pr(>|z|)"
]
)

signature_ci_low <- unname(
signature_fit_summary$conf.int[
"signature_score_1SD",
"lower .95"
]
)

signature_ci_high <- unname(
signature_fit_summary$conf.int[
"signature_score_1SD",
"upper .95"
]
)

signature_cox_dt <- data.table(
signature = "23-gene IK1-ERG concordant-down",
n_genes = length(genes),
n_patients = nrow(signature_wide),
n_events = sum(signature_wide$os_event),
hazard_ratio_per_1SD = signature_hr,
CI95_low = signature_ci_low,
CI95_high = signature_ci_high,
P_value = signature_p
)

fwrite(
signature_cox_dt,
file.path(
source_dir,
"FigureS2H_TARGET_23gene_signature_Cox.tsv"
),
sep = "\t"
)

fwrite(
signature_wide[
,
.(
patient_id,
os_years,
os_event,
signature_score
)
],
file.path(
source_dir,
"FigureS2H_TARGET_23gene_signature_patient_scores.tsv"
),
sep = "\t"
)

signature_wide[
,
signature_group := factor(
ifelse(
signature_score > median(
signature_score,
na.rm = TRUE
),
"High signature",
"Low signature"
),
levels = c(
"Low signature",
"High signature"
)
)
]

signature_surv_fit <- survfit(
Surv(
os_years,
os_event
) ~ signature_group,
data = signature_wide
)

signature_surv_summary <- summary(
signature_surv_fit
)

signature_surv_dt <- data.table(
time = signature_surv_summary$time,
survival = signature_surv_summary$surv,
confidence_low = signature_surv_summary$lower,
confidence_high = signature_surv_summary$upper,
n_risk = signature_surv_summary$n.risk,
n_event = signature_surv_summary$n.event,
n_censor = signature_surv_summary$n.censor,
signature_group = sub(
"^signature_group=",
"",
signature_surv_summary$strata
)
)

signature_surv_dt <- rbind(
data.table(
time = 0,
survival = 1,
confidence_low = 1,
confidence_high = 1,
n_risk = as.integer(
table(signature_wide$signature_group)
),
n_event = 0L,
n_censor = 0L,
signature_group = levels(
signature_wide$signature_group
)
),
signature_surv_dt,
fill = TRUE
)

signature_surv_dt[
,
signature_group := factor(
signature_group,
levels = c(
"Low signature",
"High signature"
)
)
]

signature_logrank <- survdiff(
Surv(
os_years,
os_event
) ~ signature_group,
data = signature_wide
)

signature_logrank_p <- pchisq(
signature_logrank$chisq,
df = length(signature_logrank$n) - 1,
lower.tail = FALSE
)

fwrite(
signature_surv_dt,
file.path(
source_dir,
"FigureS2H_TARGET_23gene_signature_KM.tsv"
),
sep = "\t"
)

p_signature <- ggplot(
signature_surv_dt,
aes(
x = time,
y = survival,
color = signature_group,
fill = signature_group
)
) +
geom_ribbon(
aes(
ymin = confidence_low,
ymax = confidence_high
),
alpha = 0.12,
colour = NA
) +
geom_step(
linewidth = 1
) +
scale_color_manual(
values = c(
"Low signature" = "grey50",
"High signature" = "#55BDC4"
)
) +
scale_fill_manual(
values = c(
"Low signature" = "grey50",
"High signature" = "#55BDC4"
)
) +
scale_y_continuous(
limits = c(
0,
1
),
breaks = seq(
0,
1,
0.25
)
) +
labs(
x = "Time (years)",
y = "Overall survival",
color = NULL,
fill = NULL,
title = "23-gene IK1-ERG signature"
) +
annotate(
"text",
x = Inf,
y = 0.06,
hjust = 1.05,
label = if (
signature_logrank_p < 0.001
) {
"P < 0.001"
} else {
sprintf(
"P = %.3f",
signature_logrank_p
)
},
size = 4.5
) +
theme_classic(
base_size = 13
) +
theme(
legend.position = "top",
plot.title = element_text(
hjust = 0.5
)
)

ggsave(
file.path(
figure_dir,
"FigureS2H_TARGET_23gene_signature_overall_survival.pdf"
),
p_signature,
width = 4.5,
height = 4.5,
device = cairo_pdf
)

ggsave(
file.path(
figure_dir,
"FigureS2H_TARGET_23gene_signature_overall_survival.png"
),
p_signature,
width = 4.5,
height = 4.5,
dpi = 400,
bg = "white"
)

cat(
"\n23-gene signature Cox model:\n"
)

print(
signature_cox_dt
)

cat(
"\n23-gene signature log-rank P = ",
signature_logrank_p,
"\n",
sep = ""
)
