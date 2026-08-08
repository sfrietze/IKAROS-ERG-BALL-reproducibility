#!/usr/bin/env python3

import argparse
from pathlib import Path

import anndata
import mudata
import pandas as pd
import scanpy as sc

from scenicplus.RSS import regulon_specificity_scores


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--scplus-h5mu",
        required=True,
        help="SCENIC+ MuData output",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
    )
    parser.add_argument(
        "--cell-type-column",
        default="scRNA_counts:cell_type",
    )
    parser.add_argument(
        "--target-gene",
        default="IKZF1",
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=3,
    )
    parser.add_argument(
        "--random-state",
        type=int,
        default=555,
    )
    return parser.parse_args()


def require_key(container, key, description):
    if key not in container:
        raise KeyError(
            f"Missing {description}: {key}"
        )


def main():
    args = parse_args()

    input_file = Path(args.scplus_h5mu).resolve()
    output_dir = Path(args.output_dir).resolve()

    if not input_file.exists():
        raise FileNotFoundError(
            f"Missing SCENIC+ object: {input_file}"
        )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    auc_output = (
        output_dir / "eregulon_gene_auc.h5ad"
    )
    rss_output = (
        output_dir / "regulon_specificity_scores.csv"
    )
    top_output = (
        output_dir / "top_regulons_by_cell_type.csv"
    )
    target_output = (
        output_dir
        / f"{args.target_gene}_regulons.txt"
    )

    print(f"Reading SCENIC+ object: {input_file}")
    scplus_mdata = mudata.read(input_file)

    require_key(
        scplus_mdata.mod,
        "direct_gene_based_AUC",
        "direct gene-based AUC modality",
    )
    require_key(
        scplus_mdata.mod,
        "extended_gene_based_AUC",
        "extended gene-based AUC modality",
    )
    require_key(
        scplus_mdata.uns,
        "direct_e_regulon_metadata",
        "direct eRegulon metadata",
    )
    require_key(
        scplus_mdata.uns,
        "extended_e_regulon_metadata",
        "extended eRegulon metadata",
    )

    if args.cell_type_column not in scplus_mdata.obs:
        raise KeyError(
            f"Missing cell-type column: "
            f"{args.cell_type_column}"
        )

    direct_metadata = scplus_mdata.uns[
        "direct_e_regulon_metadata"
    ]
    extended_metadata = scplus_mdata.uns[
        "extended_e_regulon_metadata"
    ]

    required_metadata_columns = {
        "Gene",
        "Gene_signature_name",
    }

    for name, metadata in [
        ("direct", direct_metadata),
        ("extended", extended_metadata),
    ]:
        missing = (
            required_metadata_columns
            - set(metadata.columns)
        )

        if missing:
            raise KeyError(
                f"{name} eRegulon metadata lacks: "
                + ", ".join(sorted(missing))
            )

    target_regulons = sorted(
        set(
            direct_metadata.loc[
                direct_metadata["Gene"]
                == args.target_gene,
                "Gene_signature_name",
            ].dropna()
        )
        | set(
            extended_metadata.loc[
                extended_metadata["Gene"]
                == args.target_gene,
                "Gene_signature_name",
            ].dropna()
        )
    )

    target_output.write_text(
        "\n".join(target_regulons)
        + ("\n" if target_regulons else "")
    )

    print(
        f"Found {len(target_regulons)} "
        f"{args.target_gene}-associated regulons"
    )

    eregulon_gene_auc = anndata.concat(
        [
            scplus_mdata[
                "direct_gene_based_AUC"
            ],
            scplus_mdata[
                "extended_gene_based_AUC"
            ],
        ],
        axis=1,
        merge="unique",
    )

    eregulon_gene_auc.obs = (
        scplus_mdata.obs
        .reindex(eregulon_gene_auc.obs_names)
        .copy()
    )

    sc.pp.neighbors(
        eregulon_gene_auc,
        use_rep="X",
        random_state=args.random_state,
    )

    sc.tl.umap(
        eregulon_gene_auc,
        random_state=args.random_state,
    )

    eregulon_gene_auc.write_h5ad(
        auc_output,
        compression="gzip",
    )

    print(f"Wrote eRegulon AUC object: {auc_output}")

    rss = regulon_specificity_scores(
        scplus_mudata=scplus_mdata,
        variable=args.cell_type_column,
        modalities=[
            "direct_gene_based_AUC",
            "extended_gene_based_AUC",
        ],
    )

    rss.to_csv(rss_output)

    top_regulons = []

    for cell_type in rss.index:
        values = (
            rss.loc[cell_type]
            .dropna()
            .sort_values(ascending=False)
            .head(args.top_n)
        )

        for rank, (regulon, score) in enumerate(
            values.items(),
            start=1,
        ):
            top_regulons.append(
                {
                    "cell_type": cell_type,
                    "rank": rank,
                    "regulon": regulon,
                    "RSS": score,
                }
            )

    top_regulons = pd.DataFrame(top_regulons)
    top_regulons.to_csv(
        top_output,
        index=False,
    )

    print(f"Wrote RSS matrix: {rss_output}")
    print(f"Wrote top regulons: {top_output}")
    print(
        f"Wrote {args.target_gene} regulons: "
        f"{target_output}"
    )


if __name__ == "__main__":
    main()
