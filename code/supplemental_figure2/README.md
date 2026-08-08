# Supplemental Figure 2

## Figure S2F

`prepare_FigureS2F_concordant_genes.R` identifies healthy developmental DEGs
and genes concordantly regulated following IK1 induction in MXP5 and PDX2.

The 480 concordant genes were clustered using row-wise z-scored healthy
B-cell expression profiles. K-means clustering was performed with `k = 5`,
`nstart = 100`, and `set.seed(123)`. The resulting clusters were ordered by
developmental expression pattern and merged into four displayed groups:
Early, mid, mid-late, and late.

The final gene set, differential-expression statistics, cluster assignments,
and heatmap row order are stored in:

`output/supplemental_tables/FigureS2F_developmental_IK1_concordant_genes.tsv`

`FigureS2F_concordant_heatmap.R` uses these saved assignments and row order
without reclustering.

## Figure S2G

`FigureS2G_marker_trajectories.R` generates the healthy B-cell developmental
and IK1-induction marker-gene trajectories.
