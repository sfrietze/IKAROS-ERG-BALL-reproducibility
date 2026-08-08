#!/usr/bin/env python3

import argparse
import pickle
import shlex
import subprocess
from pathlib import Path

import pandas as pd
import pyranges as pr
import scrublet as scr
from anndata import read_h5ad

from pycisTopic.cistopic_class import create_cistopic_object_from_fragments
from pycisTopic.diff_features import (
    find_diff_features,
    find_highly_variable_features,
    impute_accessibility,
    normalize_scores,
)
from pycisTopic.iterative_peak_calling import (
    get_consensus_peaks,
    peak_calling,
)
from pycisTopic.lda_models import evaluate_models, run_cgs_models
from pycisTopic.pseudobulk_peak_calling import export_pseudobulk
from pycisTopic.qc import get_barcodes_passing_qc_for_sample
from pycisTopic.topic_binarization import binarize_topics
from pycisTopic.utils import region_names_to_coordinates


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--rna-h5ad",
        required=True,
        help="Filtered RNA AnnData object from step 02",
    )
    parser.add_argument(
        "--fragments",
        required=True,
        help="Complete bgzip-compressed Cell Ranger ATAC fragment file",
    )
    parser.add_argument(
        "--blacklist",
        required=True,
        help="hg38 blacklist BED file",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Analysis output directory",
    )
    parser.add_argument(
        "--sample-id",
        default="10x_multiome_BM",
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
        "--macs2",
        default="macs2",
    )
    parser.add_argument(
        "--pycistopic",
        default="pycistopic",
    )
    parser.add_argument(
        "--chrom-sizes-url",
        default=(
            "http://hgdownload.cse.ucsc.edu/"
            "goldenPath/hg38/bigZips/hg38.chrom.sizes"
        ),
    )
    return parser.parse_args()


def save_pickle(value, filename):
    filename.parent.mkdir(parents=True, exist_ok=True)

    with filename.open("wb") as handle:
        pickle.dump(value, handle)


def load_pickle(filename):
    with filename.open("rb") as handle:
        return pickle.load(handle)


def subset_fragments(complete_fragments, indexes_file, output_file):
    if output_file.exists():
        print(f"Using cached fragment subset: {output_file}")
        return

    uncompressed_file = output_file.with_suffix("")

    command = (
        f"gunzip -c {shlex.quote(str(complete_fragments))} | "
        "awk 'FNR == NR {barcodes[$0]; next} "
        "$4 in barcodes {print}' "
        f"{shlex.quote(str(indexes_file))} - > "
        f"{shlex.quote(str(uncompressed_file))}"
    )

    print("Subsetting fragments to RNA-selected barcodes")
    subprocess.run(
        ["bash", "-c", command],
        check=True,
    )
    subprocess.run(
        ["bgzip", str(uncompressed_file)],
        check=True,
    )
    subprocess.run(
        ["tabix", "-p", "bed", str(output_file)],
        check=True,
    )


def load_chromosome_sizes(url):
    chromsizes = pd.read_csv(
        url,
        sep="\t",
        header=None,
        names=["Chromosome", "End"],
    )

    chromsizes["Start"] = 0
    chromsizes = chromsizes[
        ["Chromosome", "Start", "End"]
    ].copy()

    chromsizes["Chromosome"] = (
        chromsizes["Chromosome"]
        .str.replace("v", ".", regex=False)
        .str.split("_")
        .str[-1]
    )

    return pr.PyRanges(chromsizes)


def write_region_sets(region_sets, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)

    for name, regions in region_sets.items():
        output_file = output_dir / f"{name}.bed"

        (
            region_names_to_coordinates(regions.index)
            .sort_values(["Chromosome", "Start", "End"])
            .to_csv(
                output_file,
                sep="\t",
                header=False,
                index=False,
            )
        )


def main():
    args = parse_args()

    rna_file = Path(args.rna_h5ad).resolve()
    complete_fragments = Path(args.fragments).resolve()
    blacklist_file = Path(args.blacklist).resolve()
    output_dir = Path(args.output_dir).resolve()
    temp_dir = Path(args.temp_dir).resolve()

    if not rna_file.exists():
        raise FileNotFoundError(f"Missing RNA object: {rna_file}")

    if not complete_fragments.exists():
        raise FileNotFoundError(
            f"Missing complete fragment file: {complete_fragments}"
        )

    if not blacklist_file.exists():
        raise FileNotFoundError(
            f"Missing blacklist BED file: {blacklist_file}"
        )

    atac_dir = output_dir / "scATAC"
    consensus_dir = atac_dir / "consensus_peak_calling"
    pseudobulk_bed_dir = (
        consensus_dir / "pseudobulk_bed_files"
    )
    pseudobulk_bw_dir = (
        consensus_dir / "pseudobulk_bw_files"
    )
    macs_dir = consensus_dir / "MACS"
    qc_dir = atac_dir / "quality_control"
    models_dir = atac_dir / "models"

    for directory in [
        atac_dir,
        consensus_dir,
        pseudobulk_bed_dir,
        pseudobulk_bw_dir,
        macs_dir,
        qc_dir,
        models_dir,
        temp_dir,
    ]:
        directory.mkdir(parents=True, exist_ok=True)

    adata = read_h5ad(rna_file)
    scRNA_barcodes = adata.obs_names

    cell_data = adata.obs.copy()
    cell_data["sample_id"] = args.sample_id
    cell_data["cell_type"] = (
        cell_data["cell_type"]
        .astype(str)
        .str.replace(" ", "_", regex=False)
    )

    indexes_file = atac_dir / "indexes_to_match.tsv"

    cell_data.index.to_series().to_csv(
        indexes_file,
        sep="\t",
        index=False,
        header=False,
    )

    subset_fragment_file = (
        atac_dir / "atac_fragments.match_rna.tsv.gz"
    )

    subset_fragments(
        complete_fragments,
        indexes_file,
        subset_fragment_file,
    )

    fragments_dict = {
        args.sample_id: str(subset_fragment_file)
    }

    consensus_peaks_file = (
        consensus_dir / "consensus_regions.bed"
    )

    path_to_regions = {
        args.sample_id: str(consensus_peaks_file)
    }

    chromsizes = load_chromosome_sizes(
        args.chrom_sizes_url
    )

    bed_cache = pseudobulk_bed_dir / "bed_paths.pkl"
    bw_cache = pseudobulk_bed_dir / "bw_paths.pkl"

    if not bed_cache.exists() or not bw_cache.exists():
        print("Generating cell-type pseudobulks")

        bw_paths, bed_paths = export_pseudobulk(
            input_data=cell_data,
            variable="cell_type",
            sample_id_col="sample_id",
            chromsizes=chromsizes,
            bed_path=str(pseudobulk_bed_dir),
            bigwig_path=str(pseudobulk_bw_dir),
            path_to_fragments=fragments_dict,
            n_cpu=args.n_cpu,
            normalize_bigwig=True,
            temp_dir=str(temp_dir),
            split_pattern="-",
        )

        save_pickle(bed_paths, bed_cache)
        save_pickle(bw_paths, bw_cache)
    else:
        print("Using cached cell-type pseudobulks")
        bed_paths = load_pickle(bed_cache)
        bw_paths = load_pickle(bw_cache)

    peak_cache = macs_dir / "narrow_peaks_dict.pkl"

    if not peak_cache.exists():
        print("Calling cell-type peaks")

        narrow_peaks_dict = peak_calling(
            args.macs2,
            bed_paths,
            str(macs_dir),
            genome_size="hs",
            n_cpu=args.n_cpu,
            input_format="BEDPE",
            shift=73,
            ext_size=146,
            keep_dup="all",
            q_value=0.05,
            _temp_dir=str(temp_dir),
        )

        save_pickle(narrow_peaks_dict, peak_cache)
    else:
        print("Using cached cell-type peaks")
        narrow_peaks_dict = load_pickle(peak_cache)

    if not consensus_peaks_file.exists():
        print("Generating consensus peaks")

        consensus_peaks = get_consensus_peaks(
            narrow_peaks_dict,
            peak_half_width=250,
            chromsizes=chromsizes,
            path_to_blacklist=str(blacklist_file),
        )

        consensus_peaks.to_bed(
            path=str(consensus_peaks_file),
            keep=True,
            compression="infer",
            chain=False,
        )
    else:
        print("Using cached consensus peaks")

    tss_file = qc_dir / "tss.bed"

    if not tss_file.exists():
        print("Generating hg38 TSS annotations")

        subprocess.run(
            [
                args.pycistopic,
                "tss",
                "get_tss",
                "--output",
                str(tss_file),
                "--name",
                "hsapiens_gene_ensembl",
                "--to-chrom-source",
                "ucsc",
                "--ucsc",
                "hg38",
            ],
            check=True,
        )

    qc_finished = qc_dir / "FINISHED"

    if not qc_finished.exists():
        print("Running pycisTopic ATAC QC")

        subprocess.run(
            [
                args.pycistopic,
                "qc",
                "--fragments",
                str(subset_fragment_file),
                "--regions",
                str(consensus_peaks_file),
                "--tss",
                str(tss_file),
                "--output",
                str(qc_dir / args.sample_id),
            ],
            check=True,
        )

        qc_finished.touch()
    else:
        print("Using cached pycisTopic ATAC QC")

    barcodes, thresholds = (
        get_barcodes_passing_qc_for_sample(
            sample_id=args.sample_id,
            pycistopic_qc_output_dir=str(qc_dir),
            unique_fragments_threshold=None,
            tss_enrichment_threshold=12,
            frip_threshold=0.45,
            use_automatic_thresholds=True,
        )
    )

    barcodes_passing_qc = {
        args.sample_id: barcodes
    }

    save_pickle(
        barcodes_passing_qc,
        qc_dir / "bc_passing_filters.pkl",
    )

    shared_barcodes = list(
        set(barcodes) & set(scRNA_barcodes)
    )

    print(f"{len(barcodes)} barcodes passed ATAC QC")
    print(
        f"{len(shared_barcodes)} barcodes passed both "
        "RNA and ATAC filtering"
    )
    print(f"QC thresholds: {thresholds}")

    cistopic_cache = atac_dir / "cistopic_obj.pkl"

    if not cistopic_cache.exists():
        print("Creating cisTopic object")

        cistopic_obj = (
            create_cistopic_object_from_fragments(
                path_to_fragments=str(
                    subset_fragment_file
                ),
                path_to_regions=path_to_regions[
                    args.sample_id
                ],
                path_to_blacklist=str(blacklist_file),
                valid_bc=shared_barcodes,
                n_cpu=args.n_cpu,
                project=args.sample_id,
                split_pattern="-",
            )
        )

        cistopic_obj.add_cell_data(
            cell_data,
            split_pattern="-",
        )

        save_pickle(cistopic_obj, cistopic_cache)
    else:
        print("Using cached cisTopic object")
        cistopic_obj = load_pickle(cistopic_cache)

    print("Detecting ATAC doublets")

    scrub = scr.Scrublet(
        cistopic_obj.fragment_matrix.T,
        expected_doublet_rate=0.1,
    )

    scrub.scrub_doublets()
    scrub.call_doublets(threshold=0.22)

    scrublet_results = pd.DataFrame(
        {
            "Doublet_scores_fragments":
                scrub.doublet_scores_obs_,
            "Predicted_doublets_fragments":
                scrub.predicted_doublets_,
        },
        index=cistopic_obj.cell_names,
    )

    cistopic_obj.add_cell_data(
        scrublet_results,
        split_pattern="-",
    )

    singlets = cistopic_obj.cell_data.loc[
        ~cistopic_obj.cell_data[
            "Predicted_doublets_fragments"
        ].astype(bool)
    ].index.tolist()

    print(
        f"Retaining {len(singlets)} ATAC singlets from "
        f"{len(cistopic_obj.cell_names)} cells"
    )

    cistopic_obj = cistopic_obj.subset(
        singlets,
        copy=True,
        split_pattern="-",
    )

    models_cache = (
        models_dir
        / f"{args.sample_id}_models_500_iter_LDA.more_detailed.pkl"
    )

    if not models_cache.exists():
        print("Running cisTopic models")

        models = run_cgs_models(
            cistopic_obj,
            n_topics=[
                2,
                4,
                10,
                16,
                20,
                24,
                28,
                32,
                36,
                40,
                44,
                48,
            ],
            n_cpu=args.n_cpu,
            n_iter=500,
            random_state=555,
            alpha=50,
            alpha_by_topic=True,
            eta=0.1,
            eta_by_topic=False,
            save_path=None,
            _temp_dir=str(temp_dir),
        )

        save_pickle(models, models_cache)
    else:
        print("Using cached cisTopic models")
        models = load_pickle(models_cache)

    selected_topics = 20

    best_model = evaluate_models(
        models,
        select_model=selected_topics,
        return_model=True,
        metrics=[
            "Arun_2010",
            "Cao_Juan_2009",
            "Minmo_2011",
            "loglikelihood",
        ],
        plot_metrics=False,
    )

    cistopic_obj.add_LDA_model(best_model)

    cistopic_model_file = (
        atac_dir
        / f"cistopic_obj_with_model.{selected_topics}.pkl"
    )

    save_pickle(
        cistopic_obj,
        cistopic_model_file,
    )

    enhancers_dir = (
        atac_dir
        / f"candidate_enhancers_{selected_topics}_topics"
    )

    enhancers_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    otsu_cache = (
        enhancers_dir / "region_bin_topics_otsu.pkl"
    )

    if not otsu_cache.exists():
        print("Binarizing topics using Otsu thresholds")

        region_bin_topics_otsu = binarize_topics(
            cistopic_obj,
            method="otsu",
        )

        save_pickle(
            region_bin_topics_otsu,
            otsu_cache,
        )
    else:
        region_bin_topics_otsu = load_pickle(
            otsu_cache
        )

    top3k_cache = (
        enhancers_dir / "region_bin_topics_top3k.pkl"
    )

    if not top3k_cache.exists():
        print("Selecting the top 3,000 regions per topic")

        region_bin_topics_top3k = binarize_topics(
            cistopic_obj,
            method="ntop",
            ntop=3000,
        )

        save_pickle(
            region_bin_topics_top3k,
            top3k_cache,
        )
    else:
        region_bin_topics_top3k = load_pickle(
            top3k_cache
        )

    markers_cache = enhancers_dir / "markers_dict.pkl"

    if not markers_cache.exists():
        print("Identifying cell-type DARs")

        imputed_accessibility = impute_accessibility(
            cistopic_obj,
            selected_cells=None,
            selected_regions=None,
            scale_factor=10**6,
        )

        normalized_accessibility = normalize_scores(
            imputed_accessibility,
            scale_factor=10**4,
        )

        variable_regions = (
            find_highly_variable_features(
                normalized_accessibility,
                plot=False,
            )
        )

        markers_dict = find_diff_features(
            cistopic_obj,
            imputed_accessibility,
            variable="cell_type",
            var_features=variable_regions,
            split_pattern="-",
        )

        save_pickle(
            markers_dict,
            markers_cache,
        )
    else:
        markers_dict = load_pickle(markers_cache)

    region_sets_dir = enhancers_dir / "region_sets"

    write_region_sets(
        region_bin_topics_otsu,
        region_sets_dir / "Topics_otsu",
    )

    write_region_sets(
        region_bin_topics_top3k,
        region_sets_dir / "Topics_top_3k",
    )

    write_region_sets(
        markers_dict,
        region_sets_dir / "DARs_cell_type",
    )

    print(f"Wrote cisTopic object: {cistopic_model_file}")
    print(f"Wrote candidate regions: {region_sets_dir}")


if __name__ == "__main__":
    main()
