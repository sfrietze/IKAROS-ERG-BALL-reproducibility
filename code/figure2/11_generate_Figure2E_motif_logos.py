#!/usr/bin/env python3

import argparse
from pathlib import Path

import logomaker
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pyjaspar import jaspardb


MOTIF_ALIASES = {
    "SP7": "SP1",
}


LOGO_TFS = [
    "TCF7",
    "REL",
    "KLF2",
    "IKZF1",
    "IRF4",
    "PAX5",
    "RUNX1",
    "ERG",
    "GATA2",
    "CEBPA",
    "JUNB",
    "IKZF3",
    "SP7",
    "MEIS1",
    "FOS",
    "FOSB",
    "PBX1",
]


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--labels", required=True)
    parser.add_argument("--output-dir", required=True)
    return parser.parse_args()


def matrix_version(matrix_id):
    if "." not in matrix_id:
        return 0

    try:
        return int(matrix_id.rsplit(".", 1)[1])
    except ValueError:
        return 0


def is_human(motif):
    species = getattr(motif, "species", [])

    return any(
        str(species_id) == "9606"
        for species_id in species
    )


def select_motif(database, tf):
    motifs = database.fetch_motifs_by_name(tf)

    human_motifs = [
        motif for motif in motifs
        if is_human(motif)
    ]

    candidates = human_motifs or list(motifs)

    if not candidates:
        return None

    candidates.sort(
        key=lambda motif: matrix_version(motif.matrix_id),
        reverse=True,
    )

    return candidates[0]


def motif_information_matrix(motif):
    pwm = pd.DataFrame(
        {
            base: np.asarray(motif.pwm[base], dtype=float)
            for base in ["A", "C", "G", "T"]
        }
    )

    pwm = pwm.div(
        pwm.sum(axis=1),
        axis=0,
    )

    entropy = -(
        pwm * np.log2(pwm + 1e-12)
    ).sum(axis=1)

    information = 2 - entropy

    logo_matrix = pwm.mul(
        information,
        axis=0,
    )

    informative = (
        logo_matrix.sum(axis=1) > 0.2
    ).to_numpy()

    if informative.any():
        first = np.where(informative)[0][0]
        last = np.where(informative)[0][-1]
        logo_matrix = logo_matrix.iloc[
            first:last + 1
        ].reset_index(drop=True)

    return logo_matrix


def save_logo(tf, motif, output_file):
    matrix = motif_information_matrix(motif)
    width = max(1.5, matrix.shape[0] * 0.18)

    figure, axis = plt.subplots(
        figsize=(width, 0.75),
    )

    logomaker.Logo(
        matrix,
        ax=axis,
        color_scheme={
            "A": "#2CA25F",
            "C": "#3182BD",
            "G": "#F39C12",
            "T": "#E34A33",
        },
    )

    axis.set_title(
        tf,
        fontsize=9,
        pad=1,
    )
    axis.set_xlim(
        -0.5,
        matrix.shape[0] - 0.5,
    )
    axis.set_ylim(0, 2)
    axis.set_xticks([])
    axis.set_yticks([])

    for spine in axis.spines.values():
        spine.set_visible(False)

    figure.savefig(
        output_file,
        format="svg",
        transparent=True,
        bbox_inches="tight",
        pad_inches=0.01,
    )

    plt.close(figure)


def main():
    args = parse_args()

    labels_file = Path(args.labels)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    labels = pd.read_csv(labels_file)
    available_tfs = set(
        labels["TF"].astype(str)
    )

    database = jaspardb()
    records = []

    for tf in LOGO_TFS:
        if tf not in available_tfs:
            print(
                f"Warning: {tf} is absent from the "
                "Figure 2E label table"
            )

        query_name = MOTIF_ALIASES.get(tf, tf)

        motif = select_motif(
            database,
            query_name,
        )

        if motif is None:
            print(f"No JASPAR motif found: {tf}")

            records.append(
                {
                    "TF": tf,
                    "motif_source": query_name,
                    "JASPAR_ID": "",
                    "status": "not found",
                }
            )
            continue

        output_file = (
            output_dir
            / f"{tf}_motif.svg"
        )

        save_logo(
            tf,
            motif,
            output_file,
        )

        records.append(
            {
                "TF": tf,
                "motif_source": query_name,
                "JASPAR_ID": motif.matrix_id,
                "status": "generated",
            }
        )

        print(
            f"{tf} using {query_name}: {motif.matrix_id} "
            f"-> {output_file}"
        )

    pd.DataFrame(records).to_csv(
        output_dir
        / "Figure2E_motif_logo_sources.csv",
        index=False,
    )


if __name__ == "__main__":
    main()
