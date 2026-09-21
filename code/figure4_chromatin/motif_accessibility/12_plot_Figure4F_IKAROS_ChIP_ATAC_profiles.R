suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

OUT <- "output/figure4_chromatin/motif_accessibility"

# ------------------------------------------------------------
# Read deepTools --outFileNameMatrix
# ------------------------------------------------------------

read_deeptools_matrix <- function(file, nsamples, sample_names) {

  x <- read.delim(
    file,
    skip = 3,
    header = FALSE,
    check.names = FALSE
  )

  nbins <- ncol(x) / nsamples

  if (nbins != 100) {
    stop("Expected 100 bins/sample; found ", nbins)
  }

  colnames(x) <- unlist(
    lapply(sample_names, function(s)
      paste0(s, "_", seq_len(nbins)))
  )

  # mean across the 1,364 motif sites
  m <- colMeans(x, na.rm = TRUE)

  out <- data.frame(
    sample = rep(sample_names, each = nbins),
    bin = rep(seq_len(nbins), times = nsamples),
    signal = as.numeric(m)
  )

  # bin centers for 20-bp bins from -1000 to +1000
  out$position <- -990 + (out$bin - 1) * 20

  out
}

# ------------------------------------------------------------
# IKAROS ChIP
# ------------------------------------------------------------

chip <- read_deeptools_matrix(
  file.path(OUT, "IKAROS_ChIP_at_ATAC_closed_motifs.tsv"),
  nsamples = 4,
  sample_names = c(
    "CON_rep1",
    "CON_rep2",
    "IK1_rep1",
    "IK1_rep2"
  )
)

chip <- chip %>%
  mutate(
    condition = ifelse(grepl("^CON", sample), "CON", "IK1")
  )

# condition mean + replicate range
chip_sum <- chip %>%
  group_by(condition, position) %>%
  summarise(
    mean = mean(signal),
    ymin = min(signal),
    ymax = max(signal),
    .groups = "drop"
  )

# ------------------------------------------------------------
# ATAC
# ------------------------------------------------------------

atac <- read_deeptools_matrix(
  file.path(OUT, "MXP5_ATAC_at_ATAC_closed_IKAROS_motifs.tsv"),
  nsamples = 2,
  sample_names = c("CON", "IK1")
)

# ------------------------------------------------------------
# Shared appearance
# ------------------------------------------------------------

condition_cols <- c(
  "CON" = "#56B4E9",
  "IK1" = "#0072B2"
)

theme_pub <- theme_classic(base_size = 12) +
  theme(
    legend.title = element_blank(),
    legend.position = "top",
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    plot.title = element_text(size = 12, face = "bold"),
    plot.margin = margin(5.5, 8, 5.5, 5.5)
  )

# ------------------------------------------------------------
# Panel A: IKAROS ChIP
# ------------------------------------------------------------

p1 <- ggplot(
  chip_sum,
  aes(x = position, y = mean, color = condition, fill = condition)
) +
  geom_ribbon(
    aes(ymin = ymin, ymax = ymax),
    alpha = 0.15,
    color = NA
  ) +
  geom_line(linewidth = 0.9) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  scale_color_manual(values = condition_cols) +
  scale_fill_manual(values = condition_cols) +
  scale_x_continuous(
    breaks = c(-1000, 0, 1000),
    labels = c("-1 kb", "IKAROS motif", "+1 kb")
  ) +
  labs(
    title = "IKAROS ChIP-seq",
    x = NULL,
    y = "IKAROS ChIP enrichment"
  ) +
  theme_pub

# ------------------------------------------------------------
# Panel B: ATAC
# ------------------------------------------------------------

p2 <- ggplot(
  atac,
  aes(x = position, y = signal, color = sample)
) +
  geom_line(linewidth = 0.9) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  scale_color_manual(values = condition_cols) +
  scale_x_continuous(
    breaks = c(-1000, 0, 1000),
    labels = c("-1 kb", "IKAROS motif", "+1 kb")
  ) +
  labs(
    title = "ATAC-seq",
    x = "Distance from IKAROS motif",
    y = "ATAC signal"
  ) +
  theme_pub

# ------------------------------------------------------------
# Combine
# ------------------------------------------------------------

fig <- p1 / p2 +
  plot_annotation(
    title = "IKAROS motif sites within regions that lose accessibility after IK1 induction"
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

ggsave(
  file.path(OUT, "Figure4F_IKAROS_ChIP_ATAC_profiles.pdf"),
  fig,
  width = 6.2,
  height = 6.5
)

ggsave(
  file.path(OUT, "Figure4F_IKAROS_ChIP_ATAC_profiles.png"),
  fig,
  width = 6.2,
  height = 6.5,
  dpi = 300
)

cat("\nSaved:\n")
cat(file.path(OUT, "Figure4F_IKAROS_ChIP_ATAC_profiles.pdf"), "\n")
cat(file.path(OUT, "Figure4F_IKAROS_ChIP_ATAC_profiles.png"), "\n")
