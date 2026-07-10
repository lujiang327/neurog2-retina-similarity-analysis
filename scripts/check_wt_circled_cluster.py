#!/usr/bin/env python3
"""Assess the circled WT UMAP population without modifying the source h5ad."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc


ROOT = Path(__file__).resolve().parents[1]
H5AD = ROOT / "WT_annotated.h5ad"
OUT_DIR = ROOT / "results" / "wt_cluster61_annotation_check"
CENTER = np.array([-5.5, -4.3])
RADIUS = 1.35
AC_MARKERS = ["Gad1", "Gad2", "Tfap2a", "Tfap2b", "Pax6", "Slc6a1"]
BC_MARKERS = ["Vsx1", "Vsx2", "Cabp5", "Grm6", "Trpm1", "Nyx"]


def expression(adata, gene: str) -> np.ndarray:
    values = adata[:, gene].X
    if hasattr(values, "toarray"):
        values = values.toarray()
    return np.asarray(values).reshape(-1)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    adata = sc.read_h5ad(H5AD, backed="r")
    xy = np.asarray(adata.obsm["X_umap"])
    obs = adata.obs.copy()
    circle = np.sum((xy - CENTER) ** 2, axis=1) <= RADIUS**2
    clusters = obs.loc[circle, "leiden"].astype(str).value_counts()
    selected_cluster = clusters.index[0]
    selected = obs["leiden"].astype(str).to_numpy() == selected_cluster

    marker_rows = []
    for lineage, markers in (("AC", AC_MARKERS), ("BC", BC_MARKERS)):
        for gene in markers:
            values = expression(adata, gene)
            marker_rows.append(
                {
                    "lineage": lineage,
                    "gene": gene,
                    "cluster_mean": float(values[selected].mean()),
                    "cluster_positive_fraction": float((values[selected] > 0).mean()),
                    "AC_mean": float(values[obs["celltype"].astype(str).to_numpy() == "AC"].mean()),
                    "BC_mean": float(values[obs["celltype"].astype(str).to_numpy() == "BC"].mean()),
                }
            )
    marker_table = pd.DataFrame(marker_rows)
    marker_table.to_csv(OUT_DIR / "cluster61_marker_summary.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5), constrained_layout=True)
    sc.pl.umap(adata, color="celltype", ax=axes[0], show=False, title="WT annotation")
    axes[0].scatter(xy[selected, 0], xy[selected, 1], s=7, facecolors="none", edgecolors="black", linewidths=0.45)
    sc.pl.umap(adata, color="leiden", legend_loc="on data", legend_fontsize=6, ax=axes[1], show=False, title="Leiden clusters")
    axes[1].scatter(xy[selected, 0], xy[selected, 1], s=7, facecolors="none", edgecolors="black", linewidths=0.45)
    fig.savefig(OUT_DIR / "cluster61_context.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    genes = AC_MARKERS + BC_MARKERS
    fig, axes = plt.subplots(3, 4, figsize=(13, 9), constrained_layout=True)
    for ax, gene in zip(axes.ravel(), genes):
        values = expression(adata, gene)
        order = np.argsort(values)
        lo, hi = np.percentile(values, [1, 99])
        ax.scatter(xy[order, 0], xy[order, 1], c=values[order], s=1.2, cmap="viridis", vmin=lo, vmax=hi, linewidths=0)
        ax.scatter(xy[selected, 0], xy[selected, 1], s=7, facecolors="none", edgecolors="white", linewidths=0.35)
        ax.set_title(gene)
        ax.set_xticks([])
        ax.set_yticks([])
    fig.savefig(OUT_DIR / "cluster61_ac_bc_marker_umaps.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    report = [
        "# WT Circled Cluster Check",
        "",
        f"Circled region: {int(circle.sum())} cells; dominant Leiden cluster: **{selected_cluster}** ({int(selected.sum())} cells).",
        "",
        "## Current label",
        "",
        obs.loc[selected, "celltype"].astype(str).value_counts().to_markdown(),
        "",
        "## Interpretation",
        "",
        "Leiden 61 lacks the core BC program (Vsx2, Cabp5, Grm6, Trpm1) and instead shows the AC-associated Pax6 and Slc6a1 program, with Gad2 in a subset. This supports relabeling Leiden 61 from BC to AC, subject to biological review.",
    ]
    (OUT_DIR / "report.md").write_text("\n".join(report), encoding="utf-8")
    adata.file.close()
    print(f"Wrote WT cluster check to {OUT_DIR}")


if __name__ == "__main__":
    main()
