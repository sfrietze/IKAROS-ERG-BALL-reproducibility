# Figure 5 and Supplementary Figure 5

Scripts in this directory and `code/supplemental_figure5/` generate the panels and source data for Figure 5 and Supplementary Figure 5.

## Figure 5

- `01_plot_Figure5AB_histone_differential_and_chord.R`
  - Figure 5A: differential histone modification regions
  - Figure 5B: overlap of differential histone regions with IKAROS and ERG binding

- `03_compute_Figure5CD_deeptools_matrix.slurm`
  - Generates the deepTools matrix used for Figure 5C/D.
  - The processed matrix used for the manuscript is included at:
    `output/figure5/matrix/Figure5CD_matrix.mat.gz`
  - Rebuilding the matrix from BigWig files requires the pooled IKAROS and ERG signal tracks supplied as command-line arguments.

- `04_plot_Figure5C_heatmap.sh`
  - Generates the Figure 5C heatmap from the included matrix.

- `05_plot_Figure5D_profiles.R`
  - Generates the Figure 5D aggregate profiles.

## Supplementary Figure 5

- `01_plot_FigureS5A_csaw_validation.R`
- `02_plot_FigureS5B_TF_binding.R`
- `03_plot_FigureS5C_ChromHMM_emissions.R`
- `04_plot_FigureS5D_ChromHMM_alluvial.R`

Processed inputs required by these plotting scripts are included under
`data/figure5/` and `data/supplemental_figure5/`.

Panel-level source data are written to:

- `output/figure5/source_data/`
- `output/supplemental_figure5/source_data/`

