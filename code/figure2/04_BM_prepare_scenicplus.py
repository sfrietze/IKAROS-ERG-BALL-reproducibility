#!/usr/bin/env python3

import argparse
import pickle
from pathlib import Path

from anndata import read_h5ad


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--rna-h5ad",
        required=True,
        help="Filtered RNA object from step 02",
    )
    parser.add_argument(
        "--raw-h5ad",
        required=True,
        help="RNA object containing the original raw-count layer",
    )
    parser.add_argument(
        "--cistopic",
        required=True,
        help="cisTopic object with the selected LDA model",
    )
    parser.add_argument(
        "--region-sets",
        required=True,
        help="Candidate enhancer region-set directory",
    )
    parser.add_argument(
        "--ctx-db",
        required=True,
        help="cisTarget motif rankings database",
    )
    parser.add_argument(
        "--dem-db",
        required=True,
        help="cisTarget motif scores database",
    )
    parser.add_argument(
        "--motif-annotations",
        required=True,
        help="Motif annotation table",
    )
    parser.add_argument(
        "--pipeline-dir",
        required=True,
        help="Directory for the SCENIC+ Snakemake pipeline",
    )
    parser.add_argument(
        "--output-rna",
        default=None,
        help="Output RNA object with harmonized barcodes and raw counts",
    )
    parser.add_argument(
        "--sample-suffix",
        default="-10x_multiome_BM",
    )
    parser.add_argument(
        "--temp-dir",
        default="/tmp",
    )
    parser.add_argument(
        "--n-cpu",
        type=int,
        default=20,
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=555,
    )
    return parser.parse_args()


def require_path(path, description):
    path = Path(path).resolve()

    if not path.exists():
        raise FileNotFoundError(
            f"Missing {description}: {path}"
        )

    return path


def add_suffix(names, suffix):
    return [
        name if name.endswith(suffix) else f"{name}{suffix}"
        for name in names
    ]


def main():
    args = parse_args()

    rna_file = require_path(
        args.rna_h5ad,
        "filtered RNA object",
    )
    raw_file = require_path(
        args.raw_h5ad,
        "raw RNA object",
    )
    cistopic_file = require_path(
        args.cistopic,
        "cisTopic object",
    )
    region_sets = require_path(
        args.region_sets,
        "region-set directory",
    )
    ctx_db = require_path(
        args.ctx_db,
        "motif rankings database",
    )
    dem_db = require_path(
        args.dem_db,
        "motif scores database",
    )
    motif_annotations = require_path(
        args.motif_annotations,
        "motif annotation table",
    )

    pipeline_dir = Path(
        args.pipeline_dir
    ).resolve()
    pipeline_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    if args.output_rna:
        output_rna = Path(
            args.output_rna
        ).resolve()
    else:
        output_rna = rna_file.with_name(
            f"{rna_file.stem}.recode_cells.h5ad"
        )

    output_rna.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    print(f"Reading filtered RNA object: {rna_file}")
    adata = read_h5ad(rna_file)

    print(f"Reading cisTopic object: {cistopic_file}")
    with cistopic_file.open("rb") as handle:
        cistopic_obj = pickle.load(handle)

    adata.obs_names = add_suffix(
        adata.obs_names,
        args.sample_suffix,
    )

    cistopic_cells = set(cistopic_obj.cell_names)
    rna_cells = set(adata.obs_names)

    missing_from_cistopic = rna_cells - cistopic_cells

    if missing_from_cistopic:
        raise ValueError(
            f"{len(missing_from_cistopic)} RNA barcodes are "
            "absent from the cisTopic object"
        )

    print(f"Reading raw RNA object: {raw_file}")
    adata_pre = read_h5ad(raw_file)

    if adata_pre.raw is None:
        raise ValueError(
            f"The raw-count layer is absent from {raw_file}"
        )

    adata_raw = adata_pre.raw.to_adata()
    adata_raw.obs_names = add_suffix(
        adata_raw.obs_names,
        args.sample_suffix,
    )

    missing_from_raw = (
        set(adata.obs_names) - set(adata_raw.obs_names)
    )

    if missing_from_raw:
        raise ValueError(
            f"{len(missing_from_raw)} filtered RNA barcodes "
            "are absent from the raw RNA object"
        )

    adata_raw = adata_raw[
        adata.obs_names
    ].copy()

    adata.raw = adata_raw

    adata.write_h5ad(
        output_rna,
        compression="gzip",
    )

    print(f"Wrote harmonized RNA object: {output_rna}")
    print(f"RNA dimensions: {adata.shape}")
    print(f"RNA cells represented in cisTopic: {len(rna_cells)}")

    print("\nInitialize the SCENIC+ workflow with:")
    print(
        f"scenicplus init_snakemake --out_dir "
        f"{pipeline_dir}"
    )

    config_file = (
        pipeline_dir
        / "Snakemake"
        / "config"
        / "config.yaml"
    )

    print(f"\nThen edit: {config_file}")
    print("\ninput_data:")
    print(f'  cisTopic_obj_fname: "{cistopic_file}"')
    print(f'  GEX_anndata_fname: "{output_rna}"')
    print(f'  region_set_folder: "{region_sets}"')
    print(f'  ctx_db_fname: "{ctx_db}"')
    print(f'  dem_db_fname: "{dem_db}"')
    print(
        f'  path_to_motif_annotations: '
        f'"{motif_annotations}"'
    )

    print("\nparams_general:")
    print(f'  temp_dir: "{Path(args.temp_dir).resolve()}"')
    print(f"  n_cpu: {args.n_cpu}")
    print(f"  seed: {args.seed}")


if __name__ == "__main__":
    main()
