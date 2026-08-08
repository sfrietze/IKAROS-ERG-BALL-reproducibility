#!/usr/bin/env python3

import argparse
import json
from pathlib import Path

import decoupler as dc
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


INITIAL_CLUSTERS = ["5", "7", "12"]
GLOBAL_CELL_TYPES = ["B cells", "Hematopoietic stem cells"]
FINAL_EXCLUDED_CLUSTERS = ["5", "6"]

SECONDARY_CELL_TYPES = [
    "Enterochromaffin cells",
    "Epiblast cells",
    "Mammary epithelial cells",
    "Erythroblasts",
    "Fibroblasts",
    "Plasma cells",
    "Erythroid-like and erythroid precursor cells",
]

SELECTED_CELL_TYPES = [
    "B cells",
    "B cells memory",
    "B cells naive",
    "Hematopoietic stem cells",
    *SECONDARY_CELL_TYPES,
]


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        default="bm_multiome.fixed_raw.h5ad",
    )
    parser.add_argument(
        "--markers",
        default=str(Path(__file__).resolve().parents[2] / "resources" / "custom_markers_with_CLP.json"),
    )
    parser.add_argument(
        "--reference-h5ad",
        required=True,
    )
    parser.add_argument(
        "--output",
        default="work_dir.J5_global/scRNA/adata_filtered.h5ad",
    )
    return parser.parse_args()


def replace_nonfinite(matrix):
    values = matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)
    finite = values[np.isfinite(values)]

    if finite.size:
        values[~np.isfinite(values)] = np.nanmax(finite)

    return values


def main():
    args = parse_args()

    input_file = Path(args.input)
    marker_file = Path(args.markers)
    reference_file = Path(args.reference_h5ad)
    output_file = Path(args.output)

    output_file.parent.mkdir(parents=True, exist_ok=True)

    with marker_file.open() as handle:
        custom_markers = json.load(handle)

    adata = sc.read_h5ad(input_file)
    reference = sc.read_h5ad(reference_file)

    adata.obs["global_cell_type"] = adata.obs["cell_type"].astype(str)

    adata.obs["selected_Bcells"] = adata.obs[
        "global_cell_type"
    ].isin(
        [
            "Hematopoietic stem cells",
            "B cells",
            "B cells naive",
        ]
    )

    adata.obs["cell_type_plot"] = "other cell types"

    selected = adata.obs["global_cell_type"].isin(
        SELECTED_CELL_TYPES
    )

    adata.obs.loc[selected, "cell_type_plot"] = adata.obs.loc[
        selected,
        "global_cell_type",
    ]

    adata.obs["cell_type_plot2"] = adata.obs[
        "cell_type_plot"
    ].copy()

    secondary = adata.obs["global_cell_type"].isin(
        SECONDARY_CELL_TYPES
    )

    adata.obs.loc[secondary, "cell_type_plot2"] = "secondary"

    sc.tl.leiden(
        adata,
        key_added="leiden2",
        random_state=555,
        resolution=2,
    )

    marker_table = pd.DataFrame(
        [
            (cell_type, gene)
            for cell_type, genes in custom_markers.items()
            for gene in genes
        ],
        columns=["cell_type", "gene"],
    )

    dc.run_ora(
        mat=adata,
        net=marker_table,
        source="cell_type",
        target="gene",
        min_n=1,
        verbose=True,
    )

    activities = dc.get_acts(
        adata,
        obsm_key="ora_estimate",
    )

    activities.X = replace_nonfinite(activities.X)

    ranked = dc.rank_sources_groups(
        activities,
        groupby="leiden2",
        reference="rest",
        method="t-test_overestim_var",
    )

    selected_ranked = (
        ranked.loc[ranked["meanchange"] > 0]
        .sort_values("pvals_adj")
        .groupby("group", observed=False)
        .head(1)
    )

    selected_ranked = selected_ranked.loc[
        (selected_ranked["statistic"] > 15)
        & (selected_ranked["meanchange"] > 0.5)
    ]

    annotation = (
        selected_ranked
        .set_index("group")["names"]
        .to_dict()
    )

    for cluster in adata.obs["leiden2"].astype(str).unique():
        annotation.setdefault(cluster, "not classified")

    adata.obs["cell_type"] = (
        adata.obs["leiden2"]
        .astype(str)
        .map(annotation)
    )

    adata_local = adata[
        adata.obs["cell_type_plot2"] != "other cell types"
    ].copy()

    sc.pp.highly_variable_genes(
        adata_local,
        min_mean=0.0125,
        max_mean=3,
        min_disp=0.5,
    )

    reference_hv = reference.var.index[
        reference.var["highly_variable"].fillna(False)
    ]

    shared_hv = adata_local.var_names.intersection(reference_hv)
    adata_local.var.loc[shared_hv, "highly_variable"] = True

    sc.tl.pca(
        adata_local,
        svd_solver="arpack",
    )

    sc.pp.neighbors(
        adata_local,
        n_neighbors=50,
        n_pcs=12,
    )

    sc.tl.umap(adata_local)

    sc.tl.leiden(
        adata_local,
        resolution=0.6,
    )

    reference_obs = reference.obs[["cell_type"]].copy()
    reference_obs["cell_id"] = reference_obs.index.str.replace(
        "-10x_multiome_BM",
        "",
        regex=False,
    )
    reference_obs = reference_obs.set_index("cell_id")

    adata_local.obs["old_cell_type"] = reference_obs[
        "cell_type"
    ].reindex(adata_local.obs_names)

    adata_filtered = adata_local[
        adata_local.obs["leiden"].astype(str).isin(
            INITIAL_CLUSTERS
        )
    ].copy()

    adata_filtered = adata_filtered[
        adata_filtered.obs["global_cell_type"].isin(
            GLOBAL_CELL_TYPES
        )
    ].copy()

    adata_filtered = adata_filtered[
        adata_filtered.obs["old_cell_type"].isin(
            custom_markers.keys()
        )
    ].copy()

    adata_filtered.obs["cell_type"] = adata_filtered.obs[
        "old_cell_type"
    ].astype(str)

    adata_final = adata_filtered.raw.to_adata()

    sc.pp.normalize_total(
        adata_final,
        target_sum=1e4,
    )

    sc.pp.log1p(
        adata_final,
        base=2,
    )

    sc.pp.highly_variable_genes(
        adata_final,
        min_mean=0.0125,
        max_mean=3,
        min_disp=0.5,
    )

    sc.pp.regress_out(
        adata_final,
        ["pct_counts_mt"],
    )

    sc.pp.scale(
        adata_final,
        max_value=10,
    )

    sc.tl.pca(
        adata_final,
        svd_solver="arpack",
    )

    sc.pp.neighbors(
        adata_final,
        n_neighbors=20,
        n_pcs=12,
    )

    sc.tl.umap(adata_final)

    sc.tl.leiden(
        adata_final,
        resolution=0.3,
    )

    adata_final = adata_final[
        ~adata_final.obs["leiden"].astype(str).isin(
            FINAL_EXCLUDED_CLUSTERS
        )
    ].copy()

    sc.pp.neighbors(
        adata_final,
        n_neighbors=50,
        n_pcs=12,
    )

    sc.tl.umap(adata_final)

    sc.tl.leiden(
        adata_final,
        resolution=0.5,
    )

    adata_final.write_h5ad(
        output_file,
        compression="gzip",
    )

    print(f"Wrote {output_file}")
    print(f"Final shape: {adata_final.shape}")
    print(adata_final.obs["cell_type"].value_counts())


if __name__ == "__main__":
    main()
