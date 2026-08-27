# Supplemental Figure 1 inputs

Figure S1B shows RNA-seq coverage and IKZF1 splice-junction usage in MXP5 and PDX2 cells under CON and IK1 conditions.

RNA-seq signal tracks:

    data/figure3/rna_bigwig/MXP5_GFP_merged.rpkm.reverse.bw
    data/figure3/rna_bigwig/MXP5_IK_merged.rpkm.reverse.bw
    data/supplemental_figure1/rna_bigwig/PDX2_CON.RNA.reverse.rpkm.bw
    data/supplemental_figure1/rna_bigwig/PDX2_IK1.RNA.reverse.rpkm.bw

PDX2 RNA-seq BigWigs are generated with:

    code/supplemental_figure1/00_make_PDX2_RNA_bigwigs.sh

Splice-junction data are prepared with:

    code/supplemental_figure1/01_prepare_FigureS1B_IKZF1_junctions.sh
    code/supplemental_figure1/02_build_IKZF1_selected_junctions.sh

Figure S1B is generated with:

    code/supplemental_figure1/02_plot_FigureS1B_IKZF1_isoforms.R
