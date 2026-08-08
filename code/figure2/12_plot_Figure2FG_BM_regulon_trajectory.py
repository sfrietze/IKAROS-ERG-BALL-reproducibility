#!/usr/bin/env python3

import argparse
import pickle
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from scenicplus.differentiation_potential import (
    plot_map,
    plot_potential,
)

STAGES = [
    "HSC",
    "CLP",
    "Pro B",
    "Pre Bl",
    "Pre Bs",
    "Immature B",
]

STAGE_COLORS = {
    "HSC": "#C7E9C0",
    "CLP": "#74C9E3",
    "Pro B": "#ADD8E6",
    "Pre Bl": "#00008B",
    "Pre Bs": "#9E91C3",
    "Immature B": "#BA55D3",
}

ERG_ACTIVATING = "ERG_extended_+/+"
IKZF_FAMILY_MIXED = "IKZF3_extended_-/+"
IKZF_FAMILY_REPRESSIVE = "IKZF3_extended_-/-"


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--adata", required=True)
    parser.add_argument("--paths", required=True)
    parser.add_argument("--output-dir", required=True)
    return parser.parse_args()


def get_curve(
    adata,
    paths,
    feature,
    modality,
):
    figure = plt.figure()

    data = plot_potential(
        adata,
        paths,
        "main",
        feature,
        window=1,
        gam_smooth=True,
        return_data=True,
        use_ranked_dpt=True,
    )

    plt.close(figure)
    plt.close("all")

    candidate_columns = [
        column
        for column in data.columns
        if column.endswith("_all_paths")
    ]

    if not candidate_columns:
        candidate_columns = [
            column
            for column in data.columns
            if column != "distance"
        ]

    if not candidate_columns:
        raise ValueError(
            f"No trajectory values returned for {feature}"
        )

    values = data[
        candidate_columns[0]
    ].to_numpy(dtype=float)

    minimum = np.nanmin(values)
    maximum = np.nanmax(values)

    if maximum > minimum:
        values = (
            values - minimum
        ) / (
            maximum - minimum
        )

    return pd.DataFrame(
        {
            "distance": data[
                "distance"
            ].to_numpy(dtype=float),
            "value": values,
            "feature": feature,
            "modality": modality,
        }
    )


def interpolate_curve(data, grid):
    ordered = (
        data
        .sort_values("distance")
        .drop_duplicates("distance")
    )

    return np.interp(
        grid,
        ordered["distance"],
        ordered["value"],
    )


def plot_figure2f(
    adata,
    paths,
    output_dir,
):
    erg_expression = get_curve(
        adata,
        paths,
        "ERG",
        "TF expression",
    )

    ikzf1_expression = get_curve(
        adata,
        paths,
        "IKZF1",
        "TF expression",
    )

    erg_activity = get_curve(
        adata,
        paths,
        ERG_ACTIVATING,
        "Gene-based eRegulon activity",
    )

    ikzf_activity = get_curve(
        adata,
        paths,
        IKZF_FAMILY_MIXED,
        "Gene-based eRegulon activity",
    )

    curves = [
        erg_expression,
        ikzf1_expression,
        erg_activity,
        ikzf_activity,
    ]

    minimum = max(
        curve["distance"].min()
        for curve in curves
    )

    maximum = min(
        curve["distance"].max()
        for curve in curves
    )

    grid = np.linspace(
        minimum,
        maximum,
        500,
    )

    source_data = pd.DataFrame(
        {
            "pseudotime": grid,
            "ERG_expression":
                interpolate_curve(
                    erg_expression,
                    grid,
                ),
            "IKZF1_expression":
                interpolate_curve(
                    ikzf1_expression,
                    grid,
                ),
            "ERG_extended_pp_activity":
                interpolate_curve(
                    erg_activity,
                    grid,
                ),
            "IKZF_family_extended_mp_activity":
                interpolate_curve(
                    ikzf_activity,
                    grid,
                ),
        }
    )

    source_data.to_csv(
        output_dir
        / "Figure2F_regulon_trajectory_source_data.csv",
        index=False,
    )

    figure, axes = plt.subplots(
        1,
        2,
        figsize=(9, 3.4),
    )

    axes[0].plot(
        grid,
        source_data["ERG_expression"],
        color="#9E0B0F",
        linewidth=2,
        label=r"$ERG$",
    )

    axes[0].plot(
        grid,
        source_data["IKZF1_expression"],
        color="#084B83",
        linewidth=2,
        label=r"$IKZF1$",
    )

    axes[0].set_ylabel(
        "Normalized expression"
    )
    axes[0].set_xlabel(
        "Differentiation trajectory (pseudotime)"
    )
    axes[0].set_ylim(
        -0.03,
        1.05,
    )
    axes[0].legend(
        frameon=False
    )

    axes[1].plot(
        grid,
        source_data[
            "ERG_extended_pp_activity"
        ],
        color="#9E0B0F",
        linewidth=2,
        linestyle=(0, (6, 3)),
        label="ERG (+/+)",
    )

    axes[1].plot(
        grid,
        source_data[
            "IKZF_family_extended_mp_activity"
        ],
        color="#084B83",
        linewidth=2,
        linestyle=(0, (6, 3)),
        label="IKZF-family (-/+)",
    )

    axes[1].set_ylabel(
        "Regulon activity"
    )
    axes[1].set_xlabel(
        "Differentiation trajectory (pseudotime)"
    )
    axes[1].set_ylim(
        -0.03,
        1.05,
    )
    axes[1].legend(
        frameon=False
    )

    for axis in axes:
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)

    figure.tight_layout()

    figure.savefig(
        output_dir
        / "Figure2F_regulon_trajectory.pdf",
        bbox_inches="tight",
    )

    figure.savefig(
        output_dir
        / "Figure2F_regulon_trajectory.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(figure)


def make_map(
    adata,
    paths,
    feature,
    output_file,
):
    plot_map(
        adata,
        paths,
        feature,
        save=str(output_file),
        color_var="cell_type",
        window=1,
        n_grid_cols=12,
        n_grid_rows=12,
        n_neighbors=30,
        tf_traj_thr=0.35,
        tf_expr_thr=0.40,
        scale=90,
        figsize=(8, 8),
        gam_smooth=True,
        use_ranked_dpt=True,
        return_data=True,
        penalization=0.15,
        offset_frac=0.02,
        plot_streamplot=True,
        density_streamplot=0.45,
        linewidth_streamplot=1.5,
        arrowsize_streamplot=1.8,
        size=30,
    )

    plt.close("all")
    print(f"Wrote: {output_file}")


def main():
    args = parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    adata = sc.read_h5ad(
        args.adata
    )

    adata.obs["cell_type"] = pd.Categorical(
        adata.obs["cell_type"].astype(str),
        categories=STAGES,
        ordered=True,
    )

    adata.uns["cell_type_colors"] = [
        STAGE_COLORS[stage]
        for stage in STAGES
    ]

    with open(
        args.paths,
        "rb",
    ) as handle:
        paths = pickle.load(handle)

    plot_figure2f(
        adata,
        paths,
        output_dir,
    )

    make_map(
        adata,
        paths,
        ERG_ACTIVATING,
        output_dir
        / "Figure2G_ERG_extended_pp.pdf",
    )

    make_map(
        adata,
        paths,
        IKZF_FAMILY_MIXED,
        output_dir
        / "Figure2G_IKZF_family_extended_mp.pdf",
    )

    make_map(
        adata,
        paths,
        IKZF_FAMILY_REPRESSIVE,
        output_dir
        / "Figure2G_IKZF_family_extended_mm.pdf",
    )


if __name__ == "__main__":
    main()
