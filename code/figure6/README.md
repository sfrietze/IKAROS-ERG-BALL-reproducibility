# Figure 6 and Supplementary Figure 6

Scripts in this directory and `code/supplemental_figure5/` generate the panels and source data for Figure 6 and Supplementary Figure 6.

## Figure 6

- `01_plot_Figure6AB_histone_differential_and_chord.R`
  - Figure 6A: differential histone-modification regions
  - Figure 6B: overlap of differential histone regions with IKAROS and ERG binding

- `03_compute_Figure6CD_deeptools_matrix.slurm`
  - Generates the deepTools matrix used for Figure 6C/D.
  - Adds ATAC-seq signal to the six differential histone-region groups.
  - Uses ATAC, histone-modification, IKAROS, and ERG BigWig tracks.
  - Multiplies H3K9me3 signal by 100 in derived visualization tracks.
  - The raw H3K9me3 BigWigs are not modified.
  - Writes the matrix and aggregate-profile source data under `output/figure6/`.

- `04_plot_Figure6C_heatmap.sh`
  - Generates the Figure 6C heatmap.
  - Displays samples in this order:
    1. ATAC-seq
    2. H3K27ac
    3. H3K27me3
    4. H3K9me3
    5. IKAROS
    6. ERG

- `05_plot_Figure6D_profiles.R`
  - Generates the Figure 6D aggregate profiles from the deepTools profile table.

## Software requirements

The matrix and heatmap scripts require deepTools commands to be available in the active environment:

- `bigwigCompare`
- `computeMatrix`
- `plotHeatmap`
- `plotProfile`

The aggregate-profile script requires R with:

- `tidyverse`

Environment activation is intentionally not included in the repository scripts because installation locations differ among computing systems.

## Running the matrix job

Submit the matrix job from the repository root:

```bash
sbatch code/figure6/03_compute_Figure6CD_deeptools_matrix.slurm \
  IKAROS_CON.bw \
  IKAROS_IK1.bw \
  ERG_CON.bw \
  ERG_IK1.bw
```

The four transcription-factor BigWig arguments allow their locations to be supplied without embedding machine-specific paths in repository code.

After the matrix job finishes, generate the aggregate-profile plot from an R environment containing `tidyverse`:

```bash
Rscript code/figure6/05_plot_Figure6D_profiles.R
```

## Output files

- `output/figure6/matrix/Figure6CD_matrix.mat.gz`
- `output/figure6/Figure6C_histone_ATAC_IKAROS_ERG_heatmap.pdf`
- `output/figure6/Figure6D_aggregate_profiles.pdf`
- `output/figure6/source_data/Figure6D_profile_values.tsv`
- `output/figure6/source_data/Figure6D_aggregate_profile_source_data.tsv`

Derived H3K9me3 BigWigs used only for visualization are written under:

- `output/figure6/derived_tracks/`

## Supplementary Figure 6

- `01_plot_FigureS5A_csaw_validation.R`
- `02_plot_FigureS5B_TF_binding.R`
- `03_plot_FigureS5C_ChromHMM_emissions.R`
- `04_plot_FigureS5D_ChromHMM_alluvial.R`

Processed inputs are stored under:

- `data/figure6/`
- `data/supplemental_figure5/`

Panel-level source data are written under:

- `output/figure6/source_data/`
- `output/supplemental_figure5/source_data/`
