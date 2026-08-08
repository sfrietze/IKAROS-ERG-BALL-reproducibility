#!/usr/bin/env python3

import argparse
import pickle
from pathlib import Path

import anndata as ad
import dill
import mudata
import numpy as np
import pandas as pd
import scanpy as sc

from scenicplus.differentiation_potential import (
    cell_forces,
    forces_rss,
    get_embedding_dpt,
    get_path_matrix,
)
from scenicplus.scenicplus_class import mudata_to_scenicplus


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
        "--scplus-h5mu",
        required=True,
        help="SCENIC+ MuData output",
    )
    parser.add_argument(
        "--ctx-results",
        required=True,
        help="cisTarget HDF5 results",
    )
    parser.add_argument(
        "--dem-results",
        required=True,
        help="DEM HDF5 results",
    )
    parser.add_argument(
        "--rna-h5ad",
        required=True,
        help="RNA object containing the manuscript UMAP",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
    )
    parser.add_argument(
        "--n-cpu",
        type=int,
        default=20,
    )
    parser.add_argument(
        "--temp-dir",
        default="/tmp/ray_spill",
    )
    parser.add_argument(
        "--random-state",
        type=int,
        default=5,
    )
    parser.add_argument(
        "--skip-cell-forces",
        action="store_true",
    )
    return parser.parse_args()


def require_file(filename, description):
    filename = Path(filename).resolve()

    if not filename.exists():
        raise FileNotFoundError(
            f"Missing {description}: {filename}"
        )

    return filename


def save_pickle(value, filename):
    with filename.open("wb") as handle:
        pickle.dump(value, handle)


def main():
    args = parse_args()

    scplus_file = require_file(
        args.scplus_h5mu,
        "SCENIC+ MuData object",
    )
    ctx_file = require_file(
        args.ctx_results,
        "cisTarget results",
    )
    dem_file = require_file(
        args.dem_results,
        "DEM results",
    )
    rna_file = require_file(
        args.rna_h5ad,
        "RNA object",
    )

    output_dir = Path(args.output_dir).resolve()
    temp_dir = Path(args.temp_dir).resolve()

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )
    temp_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    regulon_file = output_dir / "regulon_adata.h5ad"
    paths_file = output_dir / "paths_cascade.pkl"
    forces_file = output_dir / "cell_forces.pkl"
    rss_file = output_dir / "rss_values.pkl"

    print(f"Reading SCENIC+ output: {scplus_file}")
    scplus_mdata = mudata.read(scplus_file)

    scplus_obj = mudata_to_scenicplus(
        mdata=scplus_mdata,
        path_to_cistarget_h5=str(ctx_file),
        path_to_dem_h5=str(dem_file),
    )

    auc_matrices = [
        scplus_obj.uns["eRegulon_AUC"][key].T
        for key in ["Gene_based", "Region_based"]
    ]

    data_matrix = pd.concat(
        auc_matrices,
        axis=0,
    )

    adata_regulon = ad.AnnData(
        X=data_matrix.T.copy()
    )

    adata_regulon.obs = (
        scplus_obj.metadata_cell
        .reindex(adata_regulon.obs_names)
        .copy()
    )

    if "cell_type" not in adata_regulon.obs:
        raise KeyError(
            "SCENIC+ cell metadata lacks 'cell_type'"
        )

    sc.pp.highly_variable_genes(
        adata_regulon,
        flavor="seurat",
        n_top_genes=min(
            200,
            adata_regulon.n_vars,
        ),
    )

    sc.tl.pca(
        adata_regulon,
        random_state=args.random_state,
    )

    sc.pp.neighbors(
        adata_regulon,
        use_rep="X_pca",
        random_state=args.random_state,
    )

    sc.tl.leiden(
        adata_regulon,
        resolution=1,
        random_state=args.random_state,
    )

    sc.tl.diffmap(
        adata_regulon,
        random_state=args.random_state,
    )

    expression_matrix = scplus_obj.to_df(
        "EXP"
    ).copy()

    adata_gene = ad.AnnData(
        X=expression_matrix
    )

    missing_expression_cells = (
        set(adata_regulon.obs_names)
        - set(adata_gene.obs_names)
    )

    if missing_expression_cells:
        raise ValueError(
            f"{len(missing_expression_cells)} regulon cells "
            "are absent from the expression matrix"
        )

    adata_gene = adata_gene[
        adata_regulon.obs_names
    ].copy()

    sc.pp.normalize_total(
        adata_gene,
        target_sum=1e4,
    )
    sc.pp.log1p(adata_gene)

    adata = ad.concat(
        [adata_regulon, adata_gene],
        axis=1,
        merge="unique",
        uns_merge="unique",
    ).copy()

    adata.obs = adata_regulon.obs.copy()

    for key, value in adata_regulon.obsm.items():
        adata.obsm[key] = value.copy()

    for key, value in adata_regulon.obsp.items():
        adata.obsp[key] = value.copy()

    for key, value in adata_regulon.uns.items():
        adata.uns[key] = value

    get_embedding_dpt(
        adata,
        "cell_type",
        "HSC",
        embedding_key="X_diffmap",
        n_dcs=2,
        figsize=(12, 8),
    )

    rna_adata = sc.read_h5ad(rna_file)

    missing_rna_cells = (
        set(adata.obs_names)
        - set(rna_adata.obs_names)
    )

    if missing_rna_cells:
        print(
            f"WARNING: dropping {len(missing_rna_cells)} "
            "SCENIC+ cells absent from RNA object"
        )

        common_cells = adata.obs_names.intersection(
            rna_adata.obs_names
        )

        adata = adata[common_cells].copy()

    print("Cells retained:", adata.n_obs)

    if "X_umap" not in rna_adata.obsm:
        raise KeyError(
            "The RNA object does not contain an X_umap embedding"
        )

    adata.obsm["X_umap"] = (
        rna_adata[adata.obs_names]
        .obsm["X_umap"]
        .copy()
    )

    sc.tl.paga(
        adata,
        groups="cell_type",
    )

    adata.uns["trajectory_path"] = CELL_TYPE_PATH
    adata.uns["trajectory_root_cell_type"] = "HSC"

    selected_features = {
        "TF": sorted(
            {
                feature.split("_")[0]
                for feature in adata.var_names
                if "g)" in feature
            }
        ),
        "Region": [
            feature
            for feature in adata.var_names
            if "r)" in feature
        ],
        "Gene": [
            feature
            for feature in adata.var_names
            if "g)" in feature
        ],
    }

    paths_cascade = {
        "TF": {},
        "Region": {},
        "Gene": {},
    }

    for feature_type, features in selected_features.items():
        paths_cascade[feature_type]["main"] = (
            get_path_matrix(
                adata,
                dpt_var="distance",
                path_var="clusters",
                path=CELL_TYPE_PATH,
                features=features,
                split_groups=False,
            )
        )

    save_pickle(
        paths_cascade,
        paths_file,
    )

    adata.write_h5ad(
        regulon_file,
        compression="gzip",
    )

    print(f"Wrote regulon trajectory: {regulon_file}")
    print(f"Wrote trajectory matrices: {paths_file}")
    print(f"Final dimensions: {adata.shape}")

    if not args.skip_cell_forces:
        gene_path = paths_cascade["Gene"]["main"]

        selected_egrns = sorted(
            {
                feature.split("_(")[0]
                for feature in gene_path.columns
                if "+/+" in feature
            }
        )

        if not selected_egrns:
            raise ValueError(
                "No positive (+/+) eRegulons were available "
                "for the cell-force calculation"
            )

        print(
            f"Calculating cell forces for "
            f"{len(selected_egrns)} positive eRegulons"
        )

        force_data = cell_forces(
            adata,
            paths_cascade,
            plot_type="tf_to_gene",
            window=1,
            gam_smooth=True,
            tf_traj_thr=0.7,
            tf_expr_thr=0.2,
            selected_eGRNs=selected_egrns,
            n_cpu=args.n_cpu,
            _temp_dir=str(temp_dir),
        )

        with forces_file.open("wb") as handle:
            dill.dump(force_data, handle)

        matrix = (
            adata.X.toarray()
            if hasattr(adata.X, "toarray")
            else np.asarray(adata.X)
        )

        adata.var["Score"] = np.count_nonzero(
            matrix > 1.5,
            axis=0,
        )

        rss_values = forces_rss(
            adata,
            force_data,
            "cell_type",
        )

        save_pickle(
            rss_values,
            rss_file,
        )

        adata.write_h5ad(
            regulon_file,
            compression="gzip",
        )

        print(f"Wrote cell forces: {forces_file}")
        print(f"Wrote force RSS values: {rss_file}")


if __name__ == "__main__":
    main()
