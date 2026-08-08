#!/usr/bin/env python3

import argparse
from pathlib import Path

import decoupler as dc
import numpy as np
import scanpy as sc


DONOR_DIRECTORIES = {
    "Donor1_aggregation": "donor1",
    "Donor3_aggregation": "donor3",
    "S1D2": "donor2",
    "S2D4": "donor4",
    "S2D5": "donor5",
    "S3D6": "donor6",
    "S3D7": "donor7",
    "S4D8": "donor8",
    "S4D9": "donor9",
    "S3D10": "donor10",
}


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input-dir",
        required=True,
        help="Directory containing Cell Ranger donor directories",
    )
    parser.add_argument(
        "--output",
        default="bm_multiome.fixed_raw.h5ad",
    )
    return parser.parse_args()


def read_donors(input_dir):
    adatas = []

    for directory, donor in DONOR_DIRECTORIES.items():
        matrix_dir = (
            input_dir
            / directory
            / "outs"
            / "filtered_feature_bc_matrix"
        )

        if not matrix_dir.exists():
            raise FileNotFoundError(
                f"Missing matrix directory: {matrix_dir}"
            )

        print(f"Reading {donor}: {matrix_dir}")

        donor_adata = sc.read_10x_mtx(
            matrix_dir,
            var_names="gene_symbols",
            cache=False,
        )

        donor_adata.var_names_make_unique()
        donor_adata.obs["Sample"] = donor

        donor_adata.obs_names = [
            f"{barcode}-{donor}"
            for barcode in donor_adata.obs_names
        ]

        adatas.append(donor_adata)

    return adatas


def main():
    args = parse_args()

    input_dir = Path(args.input_dir).resolve()
    output_file = Path(args.output).resolve()
    output_file.parent.mkdir(parents=True, exist_ok=True)

    adatas = read_donors(input_dir)

    adata = sc.concat(
        adatas,
        join="outer",
        merge="same",
        index_unique=None,
    )

    adata.var_names_make_unique()
    adata.obs_names_make_unique()

    print(f"Before filtering: {adata.shape}")
    print(adata.obs["Sample"].value_counts().sort_index())

    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)

    adata.var["mt"] = adata.var_names.str.startswith("MT-")

    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        percent_top=None,
        log1p=False,
        inplace=True,
    )

    adata = adata[
        (adata.obs["n_genes_by_counts"] < 2500)
        & (adata.obs["pct_counts_mt"] < 5)
    ].copy()

    print(f"After filtering: {adata.shape}")

    adata.raw = adata.copy()

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata, base=2)

    sc.pp.highly_variable_genes(
        adata,
        min_mean=0.0125,
        max_mean=3,
        min_disp=0.5,
    )

    sc.pp.regress_out(
        adata,
        ["pct_counts_mt"],
    )

    sc.pp.scale(
        adata,
        max_value=10,
    )

    sc.tl.pca(
        adata,
        svd_solver="arpack",
    )

    sc.pp.neighbors(
        adata,
        n_neighbors=10,
        n_pcs=40,
    )

    sc.tl.leiden(adata)
    sc.tl.paga(adata)
    sc.tl.umap(
        adata,
        init_pos="paga",
    )

    sc.tl.rank_genes_groups(
        adata,
        groupby="leiden",
        method="t-test",
    )

    markers = dc.get_resource("PanglaoDB")

    markers = markers[
        (markers["human"] == True)
        & (markers["canonical_marker"] == True)
    ].copy()

    markers = markers.drop_duplicates(
        subset=["cell_type", "genesymbol"]
    )

    dc.run_ora(
        mat=adata,
        net=markers,
        source="cell_type",
        target="genesymbol",
        min_n=3,
        verbose=True,
    )

    acts = dc.get_acts(
        adata,
        obsm_key="ora_estimate",
    )

    finite_values = acts.X[np.isfinite(acts.X)]

    if finite_values.size:
        max_value = np.nanmax(finite_values)
        acts.X[~np.isfinite(acts.X)] = max_value

    ranked = dc.rank_sources_groups(
        acts,
        groupby="leiden",
        reference="rest",
        method="t-test_overestim_var",
    )

    annotation = (
        ranked
        .groupby("group", observed=False)
        .head(1)
        .set_index("group")["names"]
        .to_dict()
    )

    adata.obs["cell_type"] = (
        adata.obs["leiden"]
        .map(annotation)
        .astype("category")
    )

    adata.write_h5ad(
        output_file,
        compression="gzip",
    )

    print(f"Wrote: {output_file}")
    print(f"Final shape: {adata.shape}")
    print(adata.obs["cell_type"].value_counts())


if __name__ == "__main__":
    main()
