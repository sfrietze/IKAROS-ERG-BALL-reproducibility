#!/usr/bin/env python3

import argparse
from pathlib import Path

import numpy as np
import scanpy as sc


CELL_TYPE_PATH = [
    "HSC",
    "CLP",
    "Pro B",
    "Pre Bl",
    "Pre Bs",
    "Immature B",
]


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        required=True,
        help="RNA object with harmonized cell barcodes and raw counts",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output RNA object containing the trajectory",
    )
    parser.add_argument(
        "--root-cell-type",
        default="HSC",
    )
    parser.add_argument(
        "--n-neighbors",
        type=int,
        default=50,
    )
    parser.add_argument(
        "--n-pcs",
        type=int,
        default=6,
    )
    parser.add_argument(
        "--leiden-resolution",
        type=float,
        default=0.6,
    )
    parser.add_argument(
        "--random-state",
        type=int,
        default=5,
    )
    return parser.parse_args()


def main():
    args = parse_args()

    input_file = Path(args.input).resolve()
    output_file = Path(args.output).resolve()

    if not input_file.exists():
        raise FileNotFoundError(
            f"Missing RNA object: {input_file}"
        )

    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    print(f"Reading RNA object: {input_file}")
    adata_processed = sc.read_h5ad(input_file)

    if adata_processed.raw is None:
        raise ValueError(
            "The input RNA object does not contain raw counts"
        )

    adata = adata_processed.raw.to_adata()
    adata.obs = adata_processed.obs.copy()

    if "cell_type" not in adata.obs:
        raise KeyError(
            "The input object lacks adata.obs['cell_type']"
        )

    observed_cell_types = set(
        adata.obs["cell_type"].astype(str)
    )

    missing_cell_types = (
        set(CELL_TYPE_PATH) - observed_cell_types
    )

    if missing_cell_types:
        raise ValueError(
            "The following trajectory cell types are absent: "
            + ", ".join(sorted(missing_cell_types))
        )

    adata.raw = adata.copy()

    sc.pp.recipe_zheng17(adata)

    sc.tl.pca(
        adata,
        svd_solver="arpack",
    )

    sc.pp.neighbors(
        adata,
        n_neighbors=args.n_neighbors,
        n_pcs=args.n_pcs,
    )

    sc.tl.leiden(
        adata,
        resolution=args.leiden_resolution,
        random_state=args.random_state,
    )

    sc.tl.paga(
        adata,
        groups="cell_type",
    )

    sc.tl.draw_graph(
        adata,
        init_pos="paga",
        random_state=args.random_state,
    )

    sc.tl.umap(
        adata,
        init_pos="paga",
        random_state=args.random_state,
    )

    root_cells = np.flatnonzero(
        adata.obs["cell_type"].astype(str).to_numpy()
        == args.root_cell_type
    )

    if root_cells.size == 0:
        raise ValueError(
            f"No cells found for root cell type: "
            f"{args.root_cell_type}"
        )

    adata.uns["iroot"] = int(root_cells[0])

    sc.tl.diffmap(
        adata,
        random_state=args.random_state,
    )

    sc.tl.dpt(adata)

    adata.obs["distance"] = adata.obs[
        "dpt_pseudotime"
    ]
    adata.obs["clusters"] = adata.obs[
        "cell_type"
    ].astype(str)

    adata.uns["trajectory_path"] = CELL_TYPE_PATH
    adata.uns["trajectory_root_cell_type"] = (
        args.root_cell_type
    )

    adata.write_h5ad(
        output_file,
        compression="gzip",
    )

    print(f"Wrote RNA trajectory: {output_file}")
    print(f"Final dimensions: {adata.shape}")
    print(
        adata.obs["cell_type"]
        .value_counts()
        .reindex(CELL_TYPE_PATH)
    )


if __name__ == "__main__":
    main()
