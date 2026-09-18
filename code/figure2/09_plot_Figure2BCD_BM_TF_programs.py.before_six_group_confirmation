#!/usr/bin/env python3

import argparse
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["font.family"] = "DejaVu Sans"
import numpy as np
import pandas as pd
from scipy import sparse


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

TF_GROUPS = {
    "Activated": [
        "EBF1", "PAX5", "BACH2", "ETS1", "SPIB",
        "RUNX2", "IRF1", "RARA", "IKZF1",
    ],
    "Repressed": [
        "ERG", "BCL11A", "ETV6", "ELK3", "TCF4",
        "NR3C1", "FOSL2", "GFI1", "FOXO3",
    ],
    "Unchanged": [
        "RUNX3", "CTCF", "IRF8", "IRF4", "JUNB",
        "ETS2", "IRF2", "FOXJ3", "TCF12", "ELF1",
        "FOXO1",
    ],
}


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True,
                   help="B-lineage RNA AnnData")
    p.add_argument("--umap-input", required=True,
                   help="B-lineage trajectory AnnData containing X_umap")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--stage-column", default="cell_type")
    return p.parse_args()


def dense(x):
    if sparse.issparse(x):
        x = x.toarray()
    return np.asarray(x)


def gene_vector(a, gene):
    """
    Prefer X; fall back to raw for genes absent from the HVG matrix.
    """
    if gene in a.var_names:
        x = a[:, gene].X
        source = "X"
    elif a.raw is not None and gene in a.raw.var_names:
        x = a.raw[:, gene].X
        source = "raw"
    else:
        return None, None

    return dense(x).ravel(), source


def normalize_labels(x):
    return (
        x.astype(str)
        .replace({"Pre BI": "Pre Bl"})
        .to_numpy()
    )


def build_expression_matrix(a):
    genes = []
    vectors = []
    sources = {}

    for group, group_genes in TF_GROUPS.items():
        for gene in group_genes:
            values, source = gene_vector(a, gene)

            if values is None:
                print(f"WARNING: {gene} not found; skipping")
                continue

            genes.append(gene)
            vectors.append(values)
            sources[gene] = source

    X = np.column_stack(vectors)

    print("\nTF expression sources:")
    for gene in genes:
        print(f"{gene:10s} <- {sources[gene]}")

    return genes, X


def calculate_dotplot_data(labels, genes, X):
    rows = []

    group_lookup = {
        gene: group
        for group, group_genes in TF_GROUPS.items()
        for gene in group_genes
    }

    for j, gene in enumerate(genes):
        for stage in STAGES:
            m = labels == stage
            values = X[m, j]

            rows.append({
                "group": group_lookup[gene],
                "gene": gene,
                "stage": stage,
                "mean_expression": float(np.mean(values)),
                "percent_expressing":
                    float(np.mean(values > 0) * 100.0),
            })

    return pd.DataFrame(rows)


def plot_dotplot(df, output_base):
    groups = list(TF_GROUPS.keys())

    heights = [
        len([g for g in TF_GROUPS[group]
             if g in set(df["gene"])])
        for group in groups
    ]

    fig, axes = plt.subplots(
        3,
        1,
        figsize=(4.7, 8.0),
        gridspec_kw={
            "height_ratios": heights,
            "hspace": 0.04,
        },
    )

    vmax = min(3.0, float(df["mean_expression"].max()))
    vmax = max(vmax, 1.0)

    scatter_for_colorbar = None

    for ax, group in zip(axes, groups):
        genes = [
            g for g in TF_GROUPS[group]
            if g in set(df["gene"])
        ]

        sub = df[df["group"] == group]

        for yi, gene in enumerate(genes):
            for xi, stage in enumerate(STAGES):
                row = sub[
                    (sub["gene"] == gene)
                    & (sub["stage"] == stage)
                ].iloc[0]

                size = 6 + 70 * (
                    row["percent_expressing"] / 100.0
                )

                scatter_for_colorbar = ax.scatter(
                    xi,
                    yi,
                    s=size,
                    c=[min(row["mean_expression"], vmax)],
                    cmap="Reds",
                    vmin=0,
                    vmax=vmax,
                    edgecolor="#555555",
                    linewidth=0.5,
                )

        ax.set_xlim(-0.5, len(STAGES) - 0.5)
        ax.set_ylim(len(genes) - 0.5, -0.5)

        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels(
            genes,
            fontsize=9,
            fontstyle="italic",
        )

        ax.set_ylabel(
            group,
            rotation=90,
            fontsize=10,
            labelpad=10,
        )

        if group != groups[-1]:
            ax.set_xticks([])
        else:
            ax.set_xticks(range(len(STAGES)))
            ax.set_xticklabels(
                STAGES,
                rotation=45,
                ha="right",
                fontsize=8,
            )

    # Dot size legend
    handles = []
    for pct in [25, 50, 75]:
        handles.append(
            axes[1].scatter(
                [],
                [],
                s=6 + 70 * pct / 100,
                facecolors="none",
                edgecolors="#555555",
                linewidth=0.7,
            )
        )

    axes[1].legend(
        handles,
        ["25", "50", "75"],
        title="% Expressing",
        frameon=False,
        bbox_to_anchor=(1.05, 0.0),
        loc="lower left",
        fontsize=8,
        title_fontsize=8,
    )

    cax = fig.add_axes([0.83, 0.35, 0.035, 0.15])

    cb = fig.colorbar(
        scatter_for_colorbar,
        cax=cax,
    )

    cb.set_label(
        "Mean Expr",
        fontsize=8,
    )

    fig.subplots_adjust(
        left=0.27,
        right=0.77,
        bottom=0.11,
        top=0.98,
    )

    fig.savefig(
        str(output_base) + ".pdf",
        bbox_inches="tight",
    )

    fig.savefig(
        str(output_base) + ".png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


def calculate_module_scores(genes, X):
    """
    Deterministic module score:
    z-score each TF across cells, then average TF z-scores
    within each predefined group.
    """

    gene_index = {
        gene: i
        for i, gene in enumerate(genes)
    }

    means = X.mean(axis=0)
    stds = X.std(axis=0)

    stds[stds == 0] = 1.0

    Z = (X - means) / stds

    scores = {}

    for group, group_genes in TF_GROUPS.items():
        idx = [
            gene_index[g]
            for g in group_genes
            if g in gene_index
        ]

        if not idx:
            raise ValueError(
                f"No genes available for {group}"
            )

        scores[group] = Z[:, idx].mean(axis=1)

    return scores


def plot_violins(labels, scores, output_base):
    fig, axes = plt.subplots(
        3,
        1,
        figsize=(4.2, 6.0),
        sharex=True,
        gridspec_kw={"hspace": 0.12},
    )

    positions = np.arange(1, len(STAGES) + 1)

    for ax, group in zip(axes, TF_GROUPS.keys()):
        values = [
            scores[group][labels == stage]
            for stage in STAGES
        ]

        parts = ax.violinplot(
            values,
            positions=positions,
            showmeans=False,
            showmedians=False,
            showextrema=False,
            widths=0.9,
        )

        for body, stage in zip(
            parts["bodies"],
            STAGES,
        ):
            body.set_facecolor(
                STAGE_COLORS[stage]
            )
            body.set_edgecolor("#666666")
            body.set_alpha(0.75)

        # individual cells, subsampled for readability
        rng = np.random.default_rng(555)

        for pos, stage in zip(
            positions,
            STAGES,
        ):
            vals = scores[group][
                labels == stage
            ]

            if len(vals) > 800:
                vals = rng.choice(
                    vals,
                    800,
                    replace=False,
                )

            jitter = rng.normal(
                pos,
                0.035,
                len(vals),
            )

            ax.scatter(
                jitter,
                vals,
                s=0.7,
                color="#666666",
                alpha=0.25,
                linewidths=0,
            )

        ax.set_title(
            group,
            fontsize=10,
            pad=2,
        )

        ax.axhline(
            0,
            color="#AAAAAA",
            linewidth=0.6,
        )

    axes[1].set_ylabel(
        "Aggregate TF expression (module score)"
    )

    axes[-1].set_xticks(positions)
    axes[-1].set_xticklabels(
        STAGES,
        rotation=45,
        ha="right",
        fontsize=8,
    )

    fig.savefig(
        str(output_base) + ".pdf",
        bbox_inches="tight",
    )

    fig.savefig(
        str(output_base) + ".png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


def align_umap(rna, umap):
    if "X_umap" not in umap.obsm:
        raise KeyError(
            "UMAP input does not contain X_umap"
        )

    # Exact same ordering
    if np.array_equal(
        rna.obs_names,
        umap.obs_names,
    ):
        return umap.obsm["X_umap"]

    # Exact same cells, different ordering
    if set(rna.obs_names) == set(umap.obs_names):
        index = pd.Series(
            np.arange(umap.n_obs),
            index=umap.obs_names,
        )

        order = index.loc[
            rna.obs_names
        ].to_numpy()

        return umap.obsm["X_umap"][order]

    raise ValueError(
        "RNA and UMAP objects do not contain "
        "the same cells"
    )


def plot_umaps(xy, scores, output_base):
    groups = list(TF_GROUPS.keys())

    fig, axes = plt.subplots(
        3,
        1,
        figsize=(4.2, 8.3),
        gridspec_kw={"hspace": 0.18},
    )

    for ax, group in zip(
        axes,
        groups,
    ):
        values = scores[group]

        lo = np.nanpercentile(values, 1)
        hi = np.nanpercentile(values, 99)

        sc = ax.scatter(
            xy[:, 0],
            xy[:, 1],
            c=np.clip(values, lo, hi),
            s=4,
            cmap="viridis",
            vmin=lo,
            vmax=hi,
            linewidths=0,
            rasterized=False,
        )

        ax.set_title(
            group,
            fontsize=10,
        )

        ax.set_xticks([])
        ax.set_yticks([])

        for spine in ax.spines.values():
            spine.set_visible(False)

        cb = fig.colorbar(
            sc,
            ax=ax,
            fraction=0.045,
            pad=0.02,
        )

        cb.ax.tick_params(
            labelsize=7
        )

    fig.savefig(
        str(output_base) + ".pdf",
        bbox_inches="tight",
    )

    fig.savefig(
        str(output_base) + ".png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


def main():
    args = parse_args()

    out = Path(args.output_dir)
    out.mkdir(
        parents=True,
        exist_ok=True,
    )

    print("Reading RNA:")
    print(args.input)

    rna = ad.read_h5ad(
        args.input
    )

    print("Reading UMAP:")
    print(args.umap_input)

    umap = ad.read_h5ad(
        args.umap_input
    )

    labels = normalize_labels(
        rna.obs[args.stage_column]
    )

    genes, X = build_expression_matrix(
        rna
    )

    print(
        f"\nCells: {rna.n_obs}"
    )
    print(
        f"TF genes available: {len(genes)}"
    )

    # Figure 2B
    dotplot = calculate_dotplot_data(
        labels,
        genes,
        X,
    )

    dotplot.to_csv(
        out / "Figure2B_TF_dotplot_values.csv",
        index=False,
    )

    plot_dotplot(
        dotplot,
        out / "Figure2B_BM_TF_dotplot",
    )

    # Figure 2C/D
    scores = calculate_module_scores(
        genes,
        X,
    )

    score_df = pd.DataFrame(
        scores,
        index=rna.obs_names,
    )

    score_df.insert(
        0,
        "cell_type",
        labels,
    )

    score_df.to_csv(
        out / "Figure2CD_TF_module_scores.csv"
    )

    plot_violins(
        labels,
        scores,
        out / "Figure2C_BM_TF_module_violins",
    )

    xy = align_umap(
        rna,
        umap,
    )

    plot_umaps(
        xy,
        scores,
        out / "Figure2D_BM_TF_module_umaps",
    )

    print("\nWrote:")
    for f in [
        "Figure2B_BM_TF_dotplot.pdf",
        "Figure2C_BM_TF_module_violins.pdf",
        "Figure2D_BM_TF_module_umaps.pdf",
        "Figure2B_TF_dotplot_values.csv",
        "Figure2CD_TF_module_scores.csv",
    ]:
        print(out / f)


if __name__ == "__main__":
    main()
