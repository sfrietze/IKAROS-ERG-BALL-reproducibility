# Figure 2 healthy bone marrow single-cell multiome analysis

This directory documents the healthy human bone marrow single-cell multiome
analysis used for Figure 2A-K.

The analysis integrates scRNA-seq, scATAC-seq, developmental trajectory
analysis, and SCENIC+ regulatory-network inference to examine transcription
factor programs across normal human B-cell development.

## Dataset

Paired scRNA-seq and scATAC-seq data from healthy human bone marrow were
obtained from GEO accession GSE194122.

Raw sequencing data were processed with Cell Ranger ARC against the GRCh38
reference to generate RNA gene-barcode matrices and ATAC fragment files.
Downstream RNA analysis was performed primarily with Scanpy, and regulatory
network inference was performed with SCENIC+.

The B-lineage analysis contains the developmental populations:

    HSC
    CLP
    Pro B
    Pre Bl
    Pre Bs
    Immature B

These populations were ordered from HSC through immature B cells for
developmental trajectory analyses.

## Repository organization

The main Figure 2 multiome workflow is located in:

    code/figure2/

The analysis and plotting scripts are:

    01_BM_preprocess_scRNA.py
    02_BM_select_scRNA.py
    03_BM_process_scATAC.py
    04_BM_prepare_scenicplus.py
    05_BM_RNA_trajectory.py
    06_BM_regulon_trajectory.py
    07_BM_scenicplus_downstream.py
    08_plot_Figure2A_BM_lineage_umap.py
    09_plot_Figure2BCD_BM_TF_programs.py
    10_plot_Figure2E_BM_eRegulon_dotplots.py
    11_generate_Figure2E_motif_logos.py
    12_plot_Figure2FG_BM_regulon_trajectory.py

The Figure 2H scATAC-seq track code is located at:

    code/figure2/multiome/figures/Figure2H_ERG_scATAC_tracks.R

Small resources required for plotting are stored under:

    code/figure2/multiome/resources/

Final figure outputs are stored under:

    output/figure2/figures/

Figure source-data tables are stored under:

    output/figure2/source_data/

## Large processed data

Large processed multiome objects required by the final Figure 2 and
Supplemental Figure 2 workflows are archived on Zenodo:

    DOI: 10.5281/zenodo.22084269

Archive contents used by these analyses include:

    scRNA/adata_filtered.h5ad
    scATAC/cistopic_obj_with_model.pkl
    scenicplus/scplusmdata.h5mu
    scenicplus/ctx_results.hdf5
    scenicplus/dem_results.hdf5
    scenicplus/region_to_gene_adj.tsv
    trajectory/regulon_adata.h5ad
    trajectory/paths_cascade.pkl
    pseudobulk_scATAC/HSC.bw
    pseudobulk_scATAC/CLP.bw
    pseudobulk_scATAC/Pro_B.bw
    pseudobulk_scATAC/Pre_Bl.bw
    pseudobulk_scATAC/Pre_Bs.bw
    pseudobulk_scATAC/Immature_B.bw

The Zenodo archive includes a file manifest and SHA-256 checksums. Small
figure-specific inputs, source-data tables, plotting resources, and analysis
code are maintained in this GitHub repository.

## Figure 2A: B-cell developmental UMAP

Figure 2A displays the RNA UMAP from the healthy bone marrow multiome dataset,
with non-B-lineage cells shown in gray and the B-cell developmental
populations highlighted.

The final Figure 2 analysis uses a common RNA-derived UMAP geometry for the
B-lineage cells so that UMAP-based panels are directly comparable.

The developmental sequence is:

    HSC -> CLP -> Pro B -> Pre Bl -> Pre Bs -> Immature B

The developmental path shown in Figure 2A is drawn through representative
coordinates of the ordered developmental populations.

The same final B-lineage UMAP coordinates are used for the corresponding
module-score and regulatory-trajectory visualizations rather than independently
generating a new UMAP for each panel.

## Figure 2B-D: IK1-responsive transcription factor programs

Transcription factors identified from the IK1-induction analysis were grouped
as activated, repressed, or unchanged.

Figure 2B summarizes expression of these transcription factors across healthy
B-cell precursor stages.

For Figure 2C-D, per-cell transcription-factor module scores were calculated
with Scanpy `tl.score_genes`, using matched control genes
(`ctrl_size = 50`, `n_bins = 25`).

The resulting scores represent relative enrichment of each transcription
factor program within individual cells.

Figure 2C summarizes these scores across developmental stages, and Figure 2D
projects the scores onto the common B-lineage UMAP.

## Figure 2E: SCENIC+ eRegulon activity

SCENIC+ was used to infer transcription-factor regulatory networks by
integrating target-gene expression with regulatory-region accessibility.

Figure 2E summarizes selected extended eRegulons across B-cell developmental
stages.

Gene-based eRegulon activity represents enrichment of predicted target genes,
whereas region-based activity represents enrichment of accessible regulatory
regions associated with the eRegulon.

The SCENIC+ sign notation describes the direction of gene- and region-based
components. The Figure 2 analysis includes +/+, -/+, and -/- eRegulons.

Figure 2E plotting labels and annotations are stored in:

    code/figure2/multiome/resources/Figure2E_eRegulon_labels.csv

Representative motif logos are generated by:

    code/figure2/11_generate_Figure2E_motif_logos.py

## Figure 2F-G: TF-expression and eRegulon developmental trajectories

The final Figure 2F-G analysis uses the V2 SCENIC+ analysis.

The V2 SCENIC+ inputs used to reconstruct the developmental trajectory were:

    scplusmdata.h5mu
    ctx_results.hdf5
    dem_results.hdf5

These processed objects are archived with the Figure 2 reproducibility
dataset on Zenodo (DOI: 10.5281/zenodo.22084269) under:

    scenicplus/scplusmdata.h5mu
    scenicplus/ctx_results.hdf5
    scenicplus/dem_results.hdf5

The trajectory reconstruction is performed by:

    code/figure2/06_BM_regulon_trajectory.py

This produces the matched trajectory objects:

    regulon_adata.h5ad
    paths_cascade.pkl

The two trajectory objects must originate from the same SCENIC+ analysis.

During matching of the V2 SCENIC+ cells to the RNA reference, 17 SCENIC+
cells absent from the RNA object were removed. The final trajectory object
contains 3,137 matched cells.

For final visualization, SCENIC+ cells are matched by cell barcode to the
common Figure 2 RNA UMAP coordinates. This preserves a consistent embedding
orientation and geometry across Figure 2A, Figure 2D, and Figure 2G.

The UMAP coordinates are used only as the visualization geometry for the
regulatory maps. The SCENIC+ pseudotime and regulatory trajectory calculations
remain derived from the corresponding trajectory analysis.

Figure 2F uses SCENIC+ trajectory information to visualize TF expression and
eRegulon activity along B-cell developmental pseudotime.

The plotted Figure 2F trajectories include:

    ERG RNA expression
    IKZF1 RNA expression
    ERG extended +/+ activity
    IKZF-family extended -/+ activity

Figure 2G projects selected eRegulon activity trajectories onto the common
B-lineage UMAP.

The underlying V2 SCENIC+ eRegulons plotted in Figure 2G are:

    ERG_extended_+/+
    IKZF3_extended_-/+
    IKZF3_extended_-/-

For manuscript presentation these are labeled:

    ERG extended +/+
    IKZF-family extended -/+
    IKZF-family extended -/-

The IKZF3-assigned extended eRegulons are displayed at the IKZF-family level
because IKZF-family transcription factors have closely related DNA-binding
motifs and motif assignments can therefore overlap within the family. The
underlying SCENIC+ feature identities are retained in the analysis code and
source data.

The final Figure 2F-G plotting code is:

    code/figure2/12_plot_Figure2FG_BM_regulon_trajectory.py

## Figure 2H: ERG scATAC-seq tracks

Figure 2H displays pseudobulk scATAC-seq signal across the ERG locus for the
six B-cell developmental populations.

The stage-specific BigWig inputs are:

    HSC.bw
    CLP.bw
    Pro_B.bw
    Pre_Bl.bw
    Pre_Bs.bw
    Immature_B.bw

The BigWigs represent lineage-level pseudobulk ATAC-seq coverage generated
from the corresponding cells. Pseudobulk BAM/coverage processing used
standard reads-per-million (RPM) normalization when generating the coverage
tracks.

The final Figure 2H tracks are generated with:

    code/figure2/multiome/figures/Figure2H_ERG_scATAC_tracks.R

The six stage-specific BigWigs are archived with the Figure 2
reproducibility dataset on Zenodo (DOI: 10.5281/zenodo.22084269) under:

    pseudobulk_scATAC/

After downloading the Zenodo data archive:

    export FIG2_SCATAC_BW_DIR="/path/to/pseudobulk_scATAC"
    export FIG2_GTF="/path/to/gencode.v36.annotation.gtf"

    Rscript code/figure2/multiome/figures/Figure2H_ERG_scATAC_tracks.R

The plotting workflow uses `seqsetvis`, `ssvTracks`, `GenomicRanges`,
`rtracklayer`, and `ggplot2`.

The ERG locus is displayed using the GRCh38 coordinates used by the analysis,
with gene annotation obtained from GENCODE v36.

## Software environments

The Figure 2 reconstruction was performed using the analysis environments
required by the original workflow.

The Python environment used for the reconstructed multiome and SCENIC+
analysis is recorded in:

    environment/figure2/scenicplusJ5.yml

A separate environment used for Figure 2E motif-logo generation is recorded in:

    environment/figure2/figure2_motif_logos.yml

The SCENIC+ workflow depends on packages including pycisTopic and
pycistarget. Motif-logo generation requires pyJASPAR and logomaker.

Figure 2H requires an R/Bioconductor environment containing the packages
listed in the Figure 2H script.

## External data and large intermediate files

Large Figure 2 input and intermediate datasets are intentionally not stored
in this repository.

Publicly available raw data are not duplicated because they can be obtained
directly from their original public repository, including the healthy bone
marrow multiome data from GEO accession GSE194122.

Large derived intermediate datasets are generally kept external to the
repository because of their size. These include, where applicable:

    raw FASTQ files
    Cell Ranger ARC output directories
    BAM files
    ATAC fragment files
    AnnData (.h5ad) objects
    MuData (.h5mu) objects
    SCENIC+ intermediate files
    cisTopic intermediate files
    cisTarget and DEM intermediate results
    trajectory intermediate objects

Genome-wide signal tracks required directly by final manuscript plotting code
may be retained once in the reproducibility package and reused across figures.
The developmental scATAC-seq BigWigs used by Figure 2H and Figure 3 are stored
under:

    data/figure3/developmental_scATAC/

Paths to large files used on the original computing systems are not intended
to define permanent data locations. The analysis scripts accept or document
the corresponding external inputs so that these files can be regenerated or
provided separately.

## Files retained in the repository

The reproducibility package retains the components needed to document the
analysis and connect the computational workflow to the manuscript figures.

These include:

    finalized analysis code
    finalized plotting code
    small annotation and plotting resources
    figure source-data tables
    final code-generated figure outputs used for manuscript assembly
    documentation of external inputs and analysis environments

Final code-generated Figure 2 outputs are retained under:

    output/figure2/figures/

Source-data tables are retained under:

    output/figure2/source_data/

Keeping the final figure outputs allows direct comparison between the
repository-generated results and the panels incorporated into the manuscript,
without requiring large public and intermediate datasets to be duplicated in
the repository.

## Reproducibility scope

The repository is intended to preserve the analysis logic, figure-generation
code, relevant small resources, source data, and final computational figure
outputs.

Large public inputs should be obtained from their cited public repositories.
Large derived intermediates can be regenerated from those inputs using the
documented workflow or supplied externally when required.

The intended provenance is:

    public/external input data
        -> preprocessing
        -> B-lineage RNA/ATAC analysis
        -> SCENIC+ regulatory analysis
        -> developmental trajectory analysis
        -> figure plotting scripts
        -> source-data tables
        -> final code-generated figure outputs

## Figure 2I: ERG and IKZF1 expression across healthy B-cell development

Figure 2I shows ERG and IKZF1 expression across sorted healthy human B-cell
precursor populations using bulk RNA-seq data.

The analysis uses:

    data/figure2/healthy_bcell/healthy_bcell_normalized_expression.tsv.gz
    data/figure2/healthy_bcell/healthy_bcell_sample_metadata.tsv

The developmental populations are pro-B, pre-BI, large pre-BII, and small
pre-BII cells. Expression is plotted as log2(normalized counts + 1), with
mean and SEM calculated across biological replicates.

The panel is generated by:

    code/figure2/multiome/figures/Figure2I_ERG_IKZF1_expression.R

## Figure 2J: ERG and IKAROS protein across healthy B-cell development

Figure 2J summarizes intracellular flow-cytometry measurements of ERG and
IKAROS across four matched healthy bone marrow donors.

The source measurements are stored in:

    data/figure2/flow/Figure2J_hBM_ERG_IKAROS_development.tsv

The four developmental populations are pre-B I, large pre-B II, small pre-B II,
and immature B cells. Overall differences across developmental populations are
tested separately for ERG and IKAROS using Friedman tests.

The panel and associated statistics are generated by:

    code/figure2/13_plot_Figure2J_hBM_ERG_IKAROS_development.R

## Figure 2K: ERG and IKAROS protein in CD34-positive and CD34-negative B-cell precursors

Figure 2K compares intracellular ERG and IKAROS abundance between CD34-positive
and CD34-negative cells within the CD45+CD19+CD10+Lin- B-cell precursor
population.

The stain-level measurements are stored in:

    data/figure2/flow/Figure2K_hBM_CD34_ERG_IKAROS_stain_level.tsv

Four biological replicates were each measured in two stains. The two stain
measurements are averaged within each biological replicate before statistical
testing. CD34-positive and CD34-negative measurements are compared using paired
two-sided t-tests.

The panel and associated statistics are generated by:

    code/figure2/14_plot_Figure2K_hBM_CD34_ERG_IKAROS_MFI.R
