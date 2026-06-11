from pathlib import Path
import argparse

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


PROJECT_ROOT = Path(__file__).resolve().parents[1]
NEUROG2_H5AD = PROJECT_ROOT / "new_files" / "reclustered_refined_doubletsRemoved_threshold0.8_clustered_ddanalysed_doubletScores_0.5_neurog2.h5ad"
WT_H5AD = PROJECT_ROOT / "new_files" / "WT_annotated.h5ad"
DEFAULT_FIG_DIR = PROJECT_ROOT / "results" / "figures" / "umap_reproduction_new_files"


def load_obs_umap(path):
    """Load obs and stored X_umap without loading the full expression matrix."""
    adata = sc.read_h5ad(path, backed="r")
    obs = adata.obs.copy()
    if "X_umap" not in adata.obsm:
        available = list(adata.obsm.keys())
        adata.file.close()
        raise KeyError(f"{path.name} has no obsm['X_umap']; available obsm keys: {available}")
    umap = np.asarray(adata.obsm["X_umap"])
    meta = {
        "shape": adata.shape,
        "obs_columns": list(obs.columns),
        "obsm_keys": list(adata.obsm.keys()),
        "uns_keys": list(adata.uns.keys()),
    }
    adata.file.close()
    return obs, umap, meta


def print_summary(name, obs, meta):
    print(f"\n{name}")
    print("shape:", meta["shape"])
    print("obs columns:", meta["obs_columns"])
    print("obsm keys:", meta["obsm_keys"])
    for col in ["sample", "celltype", "leiden", "predicted_doublet"]:
        if col in obs.columns:
            print(f"\n{col} counts:")
            print(obs[col].value_counts(dropna=False).head(30))


def plot_umap_categorical(ax, obs, umap, color, title, s=2.0, alpha=0.8, legend=True):
    values = obs[color].astype("category")
    cats = list(values.cat.categories)
    palette = sns.color_palette("tab20", n_colors=max(20, len(cats)))
    color_map = {cat: palette[i % len(palette)] for i, cat in enumerate(cats)}
    for cat in cats:
        mask = values == cat
        ax.scatter(
            umap[mask, 0],
            umap[mask, 1],
            s=s,
            alpha=alpha,
            linewidths=0,
            color=color_map[cat],
            label=str(cat),
        )
    ax.set_title(title)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(False)
    if legend:
        ax.legend(markerscale=4, frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)


def plot_umap_continuous(ax, obs, umap, color, title, s=2.0, alpha=0.8, cmap="viridis"):
    values = pd.to_numeric(obs[color], errors="coerce")
    sca = ax.scatter(umap[:, 0], umap[:, 1], c=values, s=s, alpha=alpha, linewidths=0, cmap=cmap)
    ax.set_title(title)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(False)
    plt.colorbar(sca, ax=ax, fraction=0.046, pad=0.04, label=color)


def save_figure(fig_dir, name):
    png = fig_dir / f"{name}.png"
    pdf = fig_dir / f"{name}.pdf"
    plt.savefig(png, bbox_inches="tight")
    plt.savefig(pdf, bbox_inches="tight")
    print(f"saved: {png}")
    print(f"saved: {pdf}")


def plot_dataset(fig_dir, prefix, obs, umap, categorical_columns, continuous_columns):
    for col in categorical_columns:
        if col not in obs.columns:
            continue
        fig, ax = plt.subplots(figsize=(7.5, 5.5))
        plot_umap_categorical(ax, obs, umap, col, f"{prefix} stored UMAP by {col}")
        save_figure(fig_dir, f"{prefix.lower()}_stored_umap_by_{col}")
        plt.close(fig)

    for col in continuous_columns:
        if col not in obs.columns:
            continue
        fig, ax = plt.subplots(figsize=(6.5, 5.5))
        plot_umap_continuous(ax, obs, umap, col, f"{prefix} stored UMAP by {col}")
        save_figure(fig_dir, f"{prefix.lower()}_stored_umap_by_{col}")
        plt.close(fig)


def plot_neurog2_split_by_sample(fig_dir, obs, umap):
    if "sample" not in obs.columns or "celltype" not in obs.columns:
        return

    samples = list(obs["sample"].astype("category").cat.categories)
    fig, axes = plt.subplots(1, len(samples), figsize=(5.2 * len(samples), 4.8), squeeze=False)
    for ax, sample in zip(axes.ravel(), samples):
        mask = obs["sample"].astype(str) == str(sample)
        plot_umap_categorical(
            ax,
            obs.loc[mask],
            umap[mask.to_numpy(), :],
            "celltype",
            str(sample),
            s=2.5,
            legend=False,
        )
    handles, labels = axes.ravel()[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, frameon=False, bbox_to_anchor=(1.01, 0.98), loc="upper left", fontsize=8)
    fig.suptitle("Neurog2 stored UMAP split by sample, colored by celltype", y=1.02)
    save_figure(fig_dir, "neurog2_stored_umap_split_sample_by_celltype")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--neurog2", type=Path, default=NEUROG2_H5AD)
    parser.add_argument("--wt", type=Path, default=WT_H5AD)
    parser.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR)
    args = parser.parse_args()

    fig_dir = args.fig_dir if args.fig_dir.is_absolute() else PROJECT_ROOT / args.fig_dir
    fig_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams["figure.dpi"] = 120
    plt.rcParams["savefig.dpi"] = 300
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42

    neurog2_obs, neurog2_umap, neurog2_meta = load_obs_umap(args.neurog2)
    wt_obs, wt_umap, wt_meta = load_obs_umap(args.wt)

    print_summary("Neurog2", neurog2_obs, neurog2_meta)
    print_summary("WT", wt_obs, wt_meta)

    plot_dataset(
        fig_dir,
        "Neurog2",
        neurog2_obs,
        neurog2_umap,
        categorical_columns=["sample", "celltype", "leiden"],
        continuous_columns=["doublet_score", "pct_counts_mt", "total_counts", "n_genes_by_counts"],
    )
    plot_dataset(
        fig_dir,
        "WT",
        wt_obs,
        wt_umap,
        categorical_columns=["sample", "celltype", "leiden"],
        continuous_columns=["pct_counts_mt", "total_counts", "n_genes_by_counts"],
    )
    plot_neurog2_split_by_sample(fig_dir, neurog2_obs, neurog2_umap)


if __name__ == "__main__":
    main()
