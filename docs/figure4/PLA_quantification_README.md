# Figure 4C PLA quantification

Raw Zeiss CZI images are archived outside the git repository.

The Fiji macro `code/figure4/06_quantify_Figure4C_PLA.ijm`:

1. imports each CZI image using Bio-Formats;
2. splits the two image channels;
3. uses channel 1 (DAPI) for nuclear segmentation;
4. converts the DAPI channel to 8-bit;
5. subtracts background using a rolling-ball radius of 50 pixels;
6. applies Otsu thresholding with a dark background;
7. applies watershed separation;
8. identifies nuclei using Analyze Particles with size 50–Infinity and circularity 0.20–1.00;
9. excludes objects touching image edges;
10. measures area, mean fluorescence, and integrated density from channel 2 (PLA);
11. writes one CSV per image.

The final source data include one row per segmented nucleus and one summary row per image.

Images containing fewer than five segmented nuclei were excluded before plotting. Exclusions are recorded in `data/figure4/PLA/Figure4C_PLA_image_inclusion.tsv`.

Panel B uses one point per image and image-level Wilcoxon rank-sum tests against the IgG control, with Benjamini-Hochberg correction.

Panel C displays nucleus-level fluorescence distributions descriptively. Nuclei were not treated as independent replicates for statistical testing.

Final groups:

- IKZF1-IgG
- IKZF1-ERG
- IKZF1-IKZF1
- IKZF1-DNMT1
