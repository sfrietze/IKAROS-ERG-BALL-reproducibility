#!/usr/bin/env python3

import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import mudata as md
import scenicplus.plotting.dotplot as scenic_dotplot


STAGES = [
    "HSC",
    "CLP",
    "Pro B",
    "Pre Bl",
    "Pre Bs",
    "Immature B",
]


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", required=True)
    return parser.parse_args()


def select_regulons(var_names, regulon_type, direction):
    selected = []

    for name in var_names:
        if regulon_type not in name:
            continue

        if direction not in name:
            continue

        selected.append(
            re.sub(r"_\(.+", "", name)
        )

    return sorted(set(selected))


def make_dotplot(
    scplus_mudata,
    output_file,
    regulon_type,
    direction,
    figsize,
):
    feature_names = select_regulons(
        scplus_mudata.var_names.astype(str),
        regulon_type,
        direction,
    )

    if not feature_names:
        raise ValueError(
            f"No {regulon_type} {direction} eRegulons found"
        )

    scenic_dotplot.heatmap_dotplot_jrb(
        scplus_mudata=scplus_mudata,
        color_modality=f"{regulon_type}_gene_based_AUC",
        size_modality=f"{regulon_type}_region_based_AUC",
        group_variable="scRNA_counts:cell_type",
        eRegulon_metadata_key=(
            f"{regulon_type}_e_regulon_metadata"
        ),
        color_feature_key="Gene_signature_name",
        size_feature_key="Region_signature_name",
        feature_name_key="eRegulon_name",
        subset_feature_names=feature_names,
        sort_data_by=f"{regulon_type}_gene_based_AUC",
        orientation="vertical",
        group_variable_order=list(reversed(STAGES)),
        split_repressor_activator=True,
        figsize=figsize,
        save=str(output_file),
    )

    print(
        f"{regulon_type} {direction}: "
        f"{len(feature_names)} eRegulons"
    )
    print(f"Wrote: {output_file}")


def main():
    args = parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    scplus_mudata = md.read(args.input)

    make_dotplot(
        scplus_mudata,
        output_dir
        / "Figure2E_eRegulon_dotplot_direct_pp.pdf",
        regulon_type="direct",
        direction="+/+",
        figsize=(5, 5),
    )

    make_dotplot(
        scplus_mudata,
        output_dir
        / "Figure2E_eRegulon_dotplot_direct_mm.pdf",
        regulon_type="direct",
        direction="-/-",
        figsize=(5, 1.1),
    )

    make_dotplot(
        scplus_mudata,
        output_dir
        / "Figure2E_eRegulon_dotplot_extended_pp.pdf",
        regulon_type="extended",
        direction="+/+",
        figsize=(5.5, 5),
    )

    make_dotplot(
        scplus_mudata,
        output_dir
        / "Figure2E_eRegulon_dotplot_extended_mm.pdf",
        regulon_type="extended",
        direction="-/-",
        figsize=(5.3, 1),
    )


if __name__ == "__main__":
    main()
