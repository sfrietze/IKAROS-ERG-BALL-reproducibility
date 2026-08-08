suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
    library(scales)
})

input_file <- "output/supplemental_figure1/source_data/IKZF1_E3_junction_comparison.tsv"

figure_dir <- "output/supplemental_figure1/figures"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

d <- fread(input_file)

d[, cell_line := factor(cell_line, levels = c("MXP5", "PDX2"))]
d[, condition := factor(condition, levels = c("CON", "IK1"))]
d[, replicate := as.character(replicate)]

junction_colors <- c(
    "Canonical E3–E4" = "#009E73",
    "E3–E8, skipping E4–E7" = "#E69F00"
)

condition_colors <- c(
    "CON" = "#7A7A7A",
    "IK1" = "#6A3D9A"
)

theme_figure <- theme_classic(base_size = 10) +
    theme(
        axis.title = element_text(color = "black"),
        axis.text = element_text(color = "black"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 10),
        legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 11),
        plot.margin = margin(5, 8, 5, 5)
    )

# -------------------------------------------------------------------------
# Panel A: schematic transcript models
# -------------------------------------------------------------------------

exons <- data.table(
    model = rep(c("Full-length IK1", "E3–E8 junction"), each = 6),
    exon = rep(paste0("E", 3:8), 2),
    x = rep(1:6, 2),
    y = rep(c(2, 1), each = 6)
)

# Only E3 and E8 are retained in the simplified skipping model.
exons[model == "E3–E8 junction" & !exon %in% c("E3", "E8"),
      retained := FALSE]
exons[is.na(retained), retained := TRUE]

segments <- data.table(
    x = c(1.28, 2.28, 3.28, 4.28, 5.28, 1.28),
    xend = c(1.72, 2.72, 3.72, 4.72, 5.72, 5.72),
    y = c(rep(2, 5), 1),
    yend = c(rep(2, 5), 1),
    model = c(rep("Full-length IK1", 5), "E3–E8 junction")
)

p_model <- ggplot() +
    geom_segment(
        data = segments,
        aes(x = x, xend = xend, y = y, yend = yend, color = model),
        linewidth = 0.9
    ) +
    geom_rect(
        data = exons[retained == TRUE],
        aes(
            xmin = x - 0.28,
            xmax = x + 0.28,
            ymin = y - 0.20,
            ymax = y + 0.20,
            fill = model
        ),
        color = "black",
        linewidth = 0.35
    ) +
    geom_text(
        data = exons[retained == TRUE],
        aes(x = x, y = y, label = exon),
        size = 3,
        color = "white",
        fontface = "bold"
    ) +
    annotate(
        "text",
        x = 0.45,
        y = 2,
        label = "IK1",
        hjust = 1,
        fontface = "bold",
        size = 3.3
    ) +
    annotate(
        "text",
        x = 0.45,
        y = 1,
        label = "E3–E8",
        hjust = 1,
        fontface = "bold",
        size = 3.3
    ) +
    annotate(
        "text",
        x = 3.5,
        y = 0.58,
        label = "skips E4–E7",
        size = 3,
        color = "#5A5A5A"
    ) +
    scale_fill_manual(values = c(
        "Full-length IK1" = "#009E73",
        "E3–E8 junction" = "#E69F00"
    )) +
    scale_color_manual(values = c(
        "Full-length IK1" = "#009E73",
        "E3–E8 junction" = "#E69F00"
    )) +
    coord_cartesian(xlim = c(0.2, 6.4), ylim = c(0.3, 2.55)) +
    labs(title = "A  Diagnostic IKZF1 transcript models") +
    theme_void(base_size = 10) +
    theme(
        legend.position = "none",
        plot.title = element_text(face = "bold", size = 11),
        plot.margin = margin(5, 8, 3, 5)
    )

# -------------------------------------------------------------------------
# Panel B: junction read counts
# -------------------------------------------------------------------------

counts <- melt(
    d,
    id.vars = c(
        "sample", "cell_line", "condition", "replicate"
    ),
    measure.vars = c("E3_E4_reads", "E3_E8_reads"),
    variable.name = "junction",
    value.name = "reads"
)

counts[, junction := factor(
    junction,
    levels = c("E3_E4_reads", "E3_E8_reads"),
    labels = c(
        "Canonical E3–E4",
        "E3–E8, skipping E4–E7"
    )
)]

p_counts <- ggplot(
    counts,
    aes(x = condition, y = reads, color = junction)
) +
    stat_summary(
        fun = mean,
        geom = "crossbar",
        aes(ymin = after_stat(y), ymax = after_stat(y)),
        position = position_dodge(width = 0.42),
        width = 0.30,
        linewidth = 0.55,
        color = "black"
    ) +
    geom_point(
        shape = 16,
        size = 2.8,
        position = position_dodge(width = 0.42)
    ) +
    facet_wrap(~cell_line) +
    scale_color_manual(values = junction_colors) +
    scale_y_log10(
        breaks = c(10, 50, 100, 500, 1000, 5000),
        labels = comma,
        expand = expansion(mult = c(0.06, 0.14))
    ) +
    labs(
        title = "B  IKZF1 splice-junction support",
        x = NULL,
        y = "Junction reads (log scale)"
    ) +
    guides(color = guide_legend(order = 1)) +
    theme_figure +
    theme(
        legend.position = "top",
        legend.box = "vertical"
    )

# -------------------------------------------------------------------------
# Panel C: E3–E8 junction fraction
# -------------------------------------------------------------------------

p_fraction <- ggplot(
    d,
    aes(x = condition, y = E3_E8_fraction, color = condition)
) +
    geom_line(
        aes(group = replicate),
        color = "grey75",
        linewidth = 0.45
    ) +
    stat_summary(
        fun = mean,
        geom = "crossbar",
        aes(ymin = after_stat(y), ymax = after_stat(y)),
        width = 0.48,
        linewidth = 0.60,
        color = "black"
    ) +
    geom_point(
        shape = 16,
        size = 3
    ) +
    facet_wrap(~cell_line) +
    scale_color_manual(values = condition_colors, guide = "none") +
    scale_y_continuous(
        limits = c(0, 0.8),
        breaks = seq(0, 0.8, 0.2),
        labels = percent_format(accuracy = 1),
        expand = expansion(mult = c(0, 0.05))
    ) +
    labs(
        title = "C  Relative abundance of the E3–E8 junction",
        x = NULL,
        y = "E3–E8 / (E3–E4 + E3–E8)"
    ) +
    theme_figure

combined <- p_model / p_counts / p_fraction +
    plot_layout(heights = c(0.62, 1.15, 1)) +
    plot_annotation(
        caption = paste(
            "CON: DOX-treated GFP vector control;",
            "IK1: DOX-induced full-length IKAROS.",
            "Points represent independent RNA-seq replicates."
        ),
        theme = theme(
            plot.caption = element_text(
                size = 8.5,
                hjust = 0,
                color = "#333333",
                margin = margin(t = 7)
            )
        )
    )

ggsave(
    file.path(figure_dir, "FigureS1B_IKZF1_junction_evidence.pdf"),
    combined,
    width = 7.2,
    height = 8.1,
    device = cairo_pdf
)

ggsave(
    file.path(figure_dir, "FigureS1B_IKZF1_junction_evidence.png"),
    combined,
    width = 7.2,
    height = 8.1,
    dpi = 600,
    bg = "white"
)

cat("\nSamples included:\n")
print(d[, .(sample, cell_line, condition, replicate)])

cat("\nCreated:\n")
cat(file.path(figure_dir, "FigureS1B_IKZF1_junction_evidence.pdf"), "\n")
cat(file.path(figure_dir, "FigureS1B_IKZF1_junction_evidence.png"), "\n")
