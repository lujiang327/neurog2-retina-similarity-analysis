#!/usr/bin/env python3
"""Plot requested synaptic and proliferation markers from recovered expression."""
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd
import scanpy as sc

from mouse_fidelity_harmonized_counts import csr_rows

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/revision_synaptic_proliferation"
SOURCE = ROOT / "neurog2_web_visualization.h5ad"
SYNAPTIC = ["Syp", "Sv2a", "Sv2b", "Bsn", "Dlg4", "Ctbp2", "Slc17a7", "Slc32a1"]
PROLIFERATION = ["Mki67", "Cdk1"]
GENES = SYNAPTIC + PROLIFERATION
SAMPLES = ["Neurog2_9SA_5weeks", "Neurog2_9SA_2mo"]
TYPES = ["MG", "MGPC", "AC", "BC", "Rod", "Cones"]


def save(fig, name):
    fig.savefig(OUT / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUT / f"{name}.svg", bbox_inches="tight")
    plt.close(fig)


def dotplot(table, groups, names, filename):
    vmax = float(table.loc[table.gene.isin(SYNAPTIC), "mean_log1p_cp10k"].max())
    norm = Normalize(0, vmax)
    fig, axes = plt.subplots(1, len(groups), figsize=(7 * len(groups) + 2, 5.8), squeeze=False)
    for ax, group, title in zip(axes[0], groups, names):
        data = table[table.group == group].set_index(["cell_type", "gene"])
        for row, ct in enumerate(TYPES):
            for col, gene in enumerate(SYNAPTIC):
                entry = data.loc[(ct, gene)]
                points = ax.scatter(col, row, s=220 * entry.fraction_positive,
                                    c=[entry.mean_log1p_cp10k], cmap="Reds", norm=norm,
                                    edgecolors="#555555", linewidths=0.3)
        ax.set_xticks(range(len(SYNAPTIC)), SYNAPTIC, rotation=45, ha="right")
        counts = table[(table.group == group) & (table.gene == SYNAPTIC[0])].set_index("cell_type").n_cells
        ax.set_yticks(range(len(TYPES)), [f"{ct} (n={counts[ct]:,})" for ct in TYPES])
        ax.set_xlim(-0.6, len(SYNAPTIC) - 0.4)
        ax.set_ylim(len(TYPES) - 0.4, -0.6)
        ax.set_title(title, pad=14)
        ax.tick_params(length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.subplots_adjust(left=0.16 if len(groups) == 1 else 0.1, right=0.84, bottom=0.25, top=0.88, wspace=0.55)
    cax = fig.add_axes([0.88, 0.34, 0.015, 0.42])
    fig.colorbar(points, cax=cax, label="Mean expression (log1p CP10K)")
    handles = [axes[0, -1].scatter([], [], s=220*f, facecolor="white", edgecolor="#555555") for f in [.1, .25, .5, 1]]
    fig.legend(handles, ["10%", "25%", "50%", "100%"], title="Cells expressing gene (>0 UMI)",
               loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0))
    save(fig, filename)


def umaps(values, obs, xy, split):
    masks = [(np.ones(len(obs), dtype=bool), "Neurog2-9SA: 5 weeks + 2 months")]
    if split:
        masks = [(obs["sample"].eq(s).to_numpy(), title) for s, title in zip(SAMPLES, ["Neurog2-9SA: 5 weeks", "Neurog2-9SA: 2 months"])]
    fig, axes = plt.subplots(len(masks), 2, figsize=(11, 4.6 * len(masks)), squeeze=False, constrained_layout=True)
    xlim = (xy[:, 0].min()-0.6, xy[:, 0].max()+0.6)
    ylim = (xy[:, 1].min()-0.6, xy[:, 1].max()+0.6)
    for row, (mask, title) in enumerate(masks):
        for col, gene in enumerate(PROLIFERATION):
            ax = axes[row, col]
            vector = values[:, GENES.index(gene)]
            vmax = max(float(vector.max()), 1e-6)
            ax.scatter(xy[mask, 0], xy[mask, 1], s=2, c="#d8d8d8", linewidths=0, rasterized=True)
            positive = mask & (vector > 0)
            order = np.flatnonzero(positive)
            order = order[np.argsort(vector[order])]
            points = ax.scatter(xy[order, 0], xy[order, 1], c=vector[order], s=7,
                                cmap="viridis", vmin=0, vmax=vmax, linewidths=0, rasterized=True)
            fig.colorbar(points, ax=ax, shrink=0.7, label="log1p CP10K")
            ax.set_title(f"{gene} | {title}\nDetected: {positive.sum():,}/{mask.sum():,} cells ({100*positive.sum()/mask.sum():.2f}%)", fontsize=10)
            ax.set(xlim=xlim, ylim=ylim, xlabel="UMAP1", ylabel="UMAP2")
            ax.set_aspect("equal", adjustable="box")
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)
    save(fig, "proliferation_umap_by_timepoint" if split else "proliferation_umap_pooled")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    adata = sc.read_h5ad(SOURCE, backed="r")
    positions = adata.var_names.get_indexer(GENES)
    assert np.all(positions >= 0), "Requested gene absent"
    keep = adata.obs["sample"].isin(SAMPLES).to_numpy()
    rows = np.flatnonzero(keep)
    obs = adata.obs.iloc[rows].copy()
    xy = np.asarray(adata.obsm["X_umap"])[keep]
    values = np.zeros((len(rows), len(GENES)), dtype=np.float32)
    counts = values.copy()
    with h5py.File(SOURCE, "r") as file:
        for start in range(0, len(rows), 256):
            block = rows[start:start+256]
            values[start:start+len(block)] = csr_rows(file["X"], block, adata.n_vars)[:, positions].toarray()
            counts[start:start+len(block)] = csr_rows(file["layers/counts"], block, adata.n_vars)[:, positions].toarray()
    adata.file.close()
    assert np.isfinite(values).all() and (values >= 0).all()
    assert np.array_equal(values > 0, counts > 0)
    np.testing.assert_allclose(counts, np.rint(counts))
    summary = []
    for group in ["pooled"] + SAMPLES:
        in_group = np.ones(len(obs), dtype=bool) if group == "pooled" else obs["sample"].eq(group).to_numpy()
        for ct in TYPES + ["All"]:
            mask = in_group if ct == "All" else in_group & obs.celltype.eq(ct).to_numpy()
            for col, gene in enumerate(GENES):
                summary.append(dict(group=group, cell_type=ct, gene=gene, n_cells=int(mask.sum()),
                                    n_positive=int((counts[mask, col] > 0).sum()),
                                    fraction_positive=float((counts[mask, col] > 0).mean()),
                                    mean_log1p_cp10k=float(values[mask, col].mean()),
                                    max_umi=int(counts[mask, col].max())))
    table = pd.DataFrame(summary)
    table.to_csv(OUT / "marker_expression_summary.csv", index=False)
    table[table.gene.isin(PROLIFERATION)].to_csv(OUT / "proliferation_detection_summary.csv", index=False)
    dotplot(table, ["pooled"], ["Neurog2-9SA: pooled 5 weeks + 2 months"], "synaptic_markers_dotplot_pooled")
    dotplot(table, SAMPLES, ["Neurog2-9SA: 5 weeks", "Neurog2-9SA: 2 months"], "synaptic_markers_dotplot_by_timepoint")
    umaps(values, obs, xy, split=False)
    umaps(values, obs, xy, split=True)
    positive = pd.DataFrame({"cell_id":obs.index.astype(str), "sample":obs["sample"].astype(str).to_numpy(),
                             "cell_type":obs.celltype.astype(str).to_numpy(), "leiden":obs.leiden.astype(str).to_numpy()})
    for gene in PROLIFERATION:
        positive[f"{gene}_umi"] = counts[:, GENES.index(gene)].astype(int)
        positive[f"{gene}_log1p_cp10k"] = values[:, GENES.index(gene)]
    positive[positive.Mki67_umi.gt(0) | positive.Cdk1_umi.gt(0)].to_csv(OUT / "proliferation_marker_positive_cells.csv", index=False)
    print(table[(table.cell_type == "All") & table.gene.isin(PROLIFERATION)].to_string(index=False))
    print("Both markers detected:", int(((counts[:, -2] > 0) & (counts[:, -1] > 0)).sum()))
    print("Output:", OUT)


if __name__ == "__main__":
    main()
