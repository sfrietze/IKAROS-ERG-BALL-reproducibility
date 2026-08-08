#!/usr/bin/env python3

import argparse
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse.csgraph import dijkstra


STAGES = ["HSC", "CLP", "Pro B", "Pre Bl", "Pre Bs", "Immature B"]

COLORS = {
    "HSC": "#C7E9C0",
    "CLP": "#74C9E3",
    "Pro B": "#ADD8E6",
    "Pre Bl": "#00008B",
    "Pre Bs": "#9E91C3",
    "Immature B": "#BA55D3",
}


def args():
    p = argparse.ArgumentParser()
    p.add_argument("--global-input", required=True)
    p.add_argument("--trajectory-input", required=True)
    p.add_argument("--output-dir", required=True)
    return p.parse_args()


def norm_labels(x):
    return x.astype(str).replace({"Pre BI": "Pre Bl"})


def stage_centers(xy, labels):
    return {
        s: np.median(xy[labels == s], axis=0)
        for s in STAGES
    }


def representative_cell(xy, labels, dpt, stage):
    """
    Representative observed cell near both the median UMAP location
    and median DPT for that stage.
    """
    idx = np.where(labels == stage)[0]

    center = np.median(xy[idx], axis=0)
    pt = np.median(dpt[idx])

    spatial = np.linalg.norm(xy[idx] - center, axis=1)
    spatial /= max(np.nanmedian(spatial), 1e-8)

    temporal = np.abs(dpt[idx] - pt)
    temporal /= max(np.nanmedian(temporal), 1e-8)

    return idx[np.nanargmin(spatial + temporal)]


def graph_path(graph, start, end, allowed):
    """
    Shortest path through the stored neighbor-distance graph,
    restricted to the two adjacent developmental stages.
    """
    allowed = np.asarray(allowed)
    sub = graph[allowed][:, allowed]

    lookup = {g: i for i, g in enumerate(allowed)}
    s = lookup[start]
    e = lookup[end]

    dist, pred = dijkstra(
        sub,
        directed=False,
        indices=s,
        return_predecessors=True,
    )

    if not np.isfinite(dist[e]):
        return None

    cur = e
    path = [cur]

    while cur != s:
        cur = pred[cur]
        if cur < 0:
            return None
        path.append(cur)

    path.reverse()

    return allowed[np.asarray(path)]


def trajectory_paths(a, labels):
    xy = a.obsm["X_umap"]
    dpt = a.obs["dpt_pseudotime"].to_numpy()
    graph = a.obsp["distances"].tocsr()

    reps = {
        s: representative_cell(xy, labels, dpt, s)
        for s in STAGES
    }

    paths = []

    for s1, s2 in zip(STAGES[:-1], STAGES[1:]):
        allowed = np.where(
            (labels == s1) | (labels == s2)
        )[0]

        p = graph_path(
            graph,
            reps[s1],
            reps[s2],
            allowed,
        )

        # Fallback to full stored graph if adjacent-stage graph is disconnected.
        if p is None:
            allowed = np.arange(a.n_obs)
            p = graph_path(
                graph,
                reps[s1],
                reps[s2],
                allowed,
            )

        if p is None:
            raise RuntimeError(
                f"No graph path found between {s1} and {s2}"
            )

        paths.append((s1, s2, p))

    return paths


def map_to_global(global_a, traj_a, traj_labels):
    out = pd.Series(
        np.nan,
        index=global_a.obs_names,
        dtype="object",
    )

    # Exact obs-name match first.
    common = global_a.obs_names.intersection(traj_a.obs_names)

    lookup = pd.Series(
        traj_labels,
        index=traj_a.obs_names,
    )

    if len(common):
        out.loc[common] = lookup.loc[common]

    # Barcode + Sample fallback.
    if (
        out.notna().sum() < len(traj_a) * 0.8
        and "Sample" in global_a.obs
        and "Sample" in traj_a.obs
    ):
        tb = pd.Index(
            traj_a.obs_names.astype(str)
        ).str.extract(r"^([ACGTN]+)", expand=False)

        gb = pd.Index(
            global_a.obs_names.astype(str)
        ).str.extract(r"^([ACGTN]+)", expand=False)

        tk = pd.Index(
            tb.astype(str)
            + "|"
            + traj_a.obs["Sample"].astype(str).str.lower().to_numpy()
        )

        gk = pd.Index(
            gb.astype(str)
            + "|"
            + global_a.obs["Sample"].astype(str).str.lower().to_numpy()
        )

        m = pd.Series(traj_labels, index=tk)
        m = m[~m.index.duplicated()]

        out[:] = m.reindex(gk).to_numpy()

    return out


def scatter_stages(ax, xy, labels, size):
    for s in STAGES:
        m = labels == s
        ax.scatter(
            xy[m, 0],
            xy[m, 1],
            s=size,
            color=COLORS[s],
            linewidths=0,
            alpha=0.85,
            rasterized=False,
            zorder=2,
        )


def clean(ax, axis_labels=False):
    ax.set_xticks([])
    ax.set_yticks([])

    if axis_labels:
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
    else:
        ax.set_xlabel("")
        ax.set_ylabel("")

    for x in ax.spines.values():
        x.set_visible(False)


def plot_paga(a, outdir):
    paga = a.uns["paga"]
    group_col = paga["groups"]
    cats = list(a.obs[group_col].cat.categories)

    conn = paga["connectivities"]
    if hasattr(conn, "toarray"):
        conn = conn.toarray()

    pos = np.asarray(paga["pos"])

    fig, ax = plt.subplots(figsize=(5, 4.5))

    # All stored PAGA connections > 0.
    for i in range(len(cats)):
        for j in range(i + 1, len(cats)):
            w = conn[i, j]

            if w <= 0:
                continue

            ax.plot(
                [pos[i, 0], pos[j, 0]],
                [pos[i, 1], pos[j, 1]],
                color="black",
                alpha=max(0.12, min(0.9, w)),
                linewidth=0.4 + 6 * w,
                zorder=1,
            )

    for i, s in enumerate(cats):
        name = "Pre Bl" if s == "Pre BI" else s

        ax.scatter(
            pos[i, 0],
            pos[i, 1],
            s=500,
            color=COLORS.get(name, "#BDBDBD"),
            edgecolor="white",
            linewidth=1,
            zorder=3,
        )

        ax.text(
            pos[i, 0],
            pos[i, 1],
            name,
            ha="center",
            va="center",
            fontsize=9,
            fontweight="bold",
            zorder=4,
        )

    clean(ax)

    fig.savefig(
        outdir / "Supplementary_Figure2_PAGA.pdf",
        bbox_inches="tight",
    )
    fig.savefig(
        outdir / "Supplementary_Figure2_PAGA.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


def main():
    x = args()
    out = Path(x.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    g = ad.read_h5ad(x.global_input)
    t = ad.read_h5ad(x.trajectory_input)

    labels = norm_labels(t.obs["cell_type"]).to_numpy()

    gxy = g.obsm["X_umap"]
    txy = t.obsm["X_umap"]

    global_stage = map_to_global(g, t, labels)
    # Global panel: show only the curated B-lineage selection.
    # This removes mapped lineage cells scattered elsewhere in the global UMAP.
    if "selected_Bcells" not in g.obs:
        raise KeyError("Global AnnData is missing selected_Bcells")

    selected_col = g.obs["selected_Bcells"]

    if pd.api.types.is_bool_dtype(selected_col):
        selected_bcells = selected_col.fillna(False).to_numpy()

    elif pd.api.types.is_numeric_dtype(selected_col):
        selected_bcells = (
            selected_col.fillna(0).astype(float).to_numpy() != 0
        )

    else:
        selected_bcells = (
            selected_col.astype(str)
            .str.strip()
            .str.lower()
            .isin([
                "true", "t", "1", "yes", "y",
                "selected", "bcell", "b_cell", "b cell",
            ])
            .to_numpy()
        )

    highlight = (
        global_stage.isin(STAGES).to_numpy()
        & selected_bcells
    )

    print("selected_Bcells:", int(selected_bcells.sum()))
    print("Mapped lineage cells plotted:", int(highlight.sum()))

    centers = stage_centers(txy, labels)
    paths = trajectory_paths(t, labels)

    plt.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": 9,
    })

    fig, ax = plt.subplots(
        1,
        2,
        figsize=(10, 4.6),
        gridspec_kw={"wspace": 0.10},
    )

    # Left: global UMAP with lineage highlighted.
    ax[0].scatter(
        gxy[:, 0],
        gxy[:, 1],
        s=1,
        color="#D9D9D9",
        linewidths=0,
        alpha=0.55,
        rasterized=False,
    )

    scatter_stages(
        ax[0],
        gxy[highlight],
        global_stage[highlight].to_numpy(),
        2,
    )

    clean(ax[0], axis_labels=True)

    # Right: lineage-only UMAP.
    scatter_stages(ax[1], txy, labels, 3)

    # Graph-derived trajectory.
    for s1, s2, path in paths:
        pxy = txy[path]

        ax[1].plot(
            pxy[:, 0],
            pxy[:, 1],
            color="black",
            linewidth=2,
            zorder=5,
        )

        # Direction arrow at end of each graph-derived segment.
        if len(pxy) >= 2:
            ax[1].annotate(
                "",
                xy=pxy[-1],
                xytext=pxy[-2],
                arrowprops=dict(
                    arrowstyle="-|>",
                    color="black",
                    lw=2,
                    mutation_scale=13,
                ),
                zorder=6,
            )

    for s in STAGES:
        xx, yy = centers[s]

        ax[1].text(
            xx,
            yy,
            s,
            color="white",
            fontsize=8,
            ha="center",
            va="center",
            bbox=dict(
                boxstyle="round,pad=0.18",
                facecolor="#444444",
                edgecolor="none",
                alpha=0.9,
            ),
            zorder=7,
        )

    clean(ax[1])

    fig.savefig(
        out / "Figure2A_BM_lineage_umap.pdf",
        bbox_inches="tight",
    )
    fig.savefig(
        out / "Figure2A_BM_lineage_umap.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    plot_paga(t, out)

    print("Wrote:")
    print(out / "Figure2A_BM_lineage_umap.pdf")
    print(out / "Figure2A_BM_lineage_umap.png")
    print(out / "Supplementary_Figure2_PAGA.pdf")
    print(out / "Supplementary_Figure2_PAGA.png")


if __name__ == "__main__":
    main()
