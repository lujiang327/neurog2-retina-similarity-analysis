#!/usr/bin/env python3
"""Create label-independent, shared-feature fidelity heatmaps for Neurog2 vs WT."""
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from anndata import AnnData
from scipy import sparse

from mouse_fidelity_harmonized_counts import COUNTS, FINAL, WT, csr_rows, normalize_log1p


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "mouse_fidelity_harmonized"
CELL_TYPES = ["AC", "BC", "Cones", "MG", "Rod"]
SAMPLES = {"Neurog2_9SA_5weeks", "Neurog2_9SA_2mo"}
MIN_WT_FRACTION = 0.05
N_HVGS = 2000


def similarity_matrix(neurog_centroids, wt_centroids):
    pearson = pd.DataFrame(index=CELL_TYPES, columns=CELL_TYPES, dtype=float)
    cosine = pearson.copy()
    for source_index, source_type in enumerate(CELL_TYPES):
        x = neurog_centroids[source_index]
        for wt_index, wt_type in enumerate(CELL_TYPES):
            y = wt_centroids[wt_index]
            cosine.loc[source_type, wt_type] = x @ y / (np.linalg.norm(x) * np.linalg.norm(y))
            x_centered, y_centered = x - x.mean(), y - y.mean()
            pearson.loc[source_type, wt_type] = (
                x_centered @ y_centered
                / (np.linalg.norm(x_centered) * np.linalg.norm(y_centered))
            )
    return pearson, cosine


def save_plot(results, out_path):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    for ax, (method, values) in zip(axes, results.items()):
        sns.heatmap(values, annot=True, fmt=".2f", cmap="YlGnBu", vmin=0, vmax=1, linewidths=0.5, ax=ax)
        ax.set_xlabel("WT centroid")
        ax.set_ylabel("Pooled Neurog2 centroid")
        ax.set_title(method)
    fig.savefig(out_path, dpi=220, bbox_inches="tight")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    wt = sc.read_h5ad(WT, backed="r")
    final = sc.read_h5ad(FINAL, backed="r")
    initial = sc.read_h5ad(COUNTS, backed="r")
    wt_genes = pd.Index(wt.raw.var_names.astype(str))
    source_genes = pd.Index(initial.raw.var_names.astype(str))
    shared = wt_genes.intersection(source_genes, sort=False)
    wt_shared_positions = wt_genes.get_indexer(shared)
    source_shared_positions = source_genes.get_indexer(shared)

    final_keys = final.obs["sample"].astype(str) + "|" + final.obs_names.astype(str)
    initial_keys = initial.obs["sample"].astype(str) + "|" + initial.obs_names.astype(str)
    source_lookup = pd.Series(np.arange(initial.n_obs), index=initial_keys)
    source_rows = final_keys.map(source_lookup).fillna(-1).astype(int).to_numpy()
    final_labels = final.obs["celltype"].astype(str).to_numpy()
    final_samples = final.obs["sample"].astype(str).to_numpy()
    wt_labels = wt.obs["celltype"].astype(str).to_numpy()

    with h5py.File(WT, "r") as wt_file, h5py.File(COUNTS, "r") as counts_file:
        wt_group = wt_file["raw"]["X"]
        wt_matrix = sparse.csr_matrix(
            (wt_group["data"][:], wt_group["indices"][:], wt_group["indptr"][:]),
            shape=(wt.n_obs, wt.n_vars),
        )
        wt_shared = normalize_log1p(wt_matrix)[:, wt_shared_positions]

        detected = np.asarray((wt_shared > 0).mean(axis=0)).ravel() >= MIN_WT_FRACTION
        technical = np.array([
            gene.startswith(("mt-", "Rpl", "Rps")) for gene in shared
        ])
        broad_mask = detected & ~technical
        broad_genes = shared[broad_mask]

        # Standard Seurat HVGs are selected using WT expression only, not Neurog2 labels.
        hvg_input = AnnData(wt_shared[:, broad_mask].copy())
        hvg_input.var_names = broad_genes
        sc.pp.highly_variable_genes(hvg_input, flavor="seurat", n_top_genes=N_HVGS)
        hvg_genes = broad_genes[hvg_input.var["highly_variable"].to_numpy()]

        pd.DataFrame({"gene": broad_genes}).to_csv(OUT / "broad_shared_expressed_genes.csv", index=False)
        pd.DataFrame({"gene": hvg_genes}).to_csv(OUT / "wt_seurat_hvg_genes.csv", index=False)
        panels = {"Broad shared expressed genes": broad_genes, "WT-only Seurat HVGs": hvg_genes}
        panel_results = {}
        raw_group = counts_file["raw"]["X"]

        for panel_name, panel_genes in panels.items():
            wt_positions = wt_genes.get_indexer(panel_genes)
            source_positions = source_genes.get_indexer(panel_genes)
            wt_panel = wt_matrix
            wt_panel = normalize_log1p(wt_panel)[:, wt_positions]
            wt_centroids = np.vstack([
                np.asarray(wt_panel[wt_labels == cell_type].mean(axis=0)).ravel()
                for cell_type in CELL_TYPES
            ])
            sums = {cell_type: np.zeros(len(panel_genes), dtype=float) for cell_type in CELL_TYPES}
            counts = {cell_type: 0 for cell_type in CELL_TYPES}
            for start in range(0, final.n_obs, 128):
                end = min(start + 128, final.n_obs)
                rows = np.arange(start, end)
                valid = (
                    (source_rows[rows] >= 0)
                    & np.isin(final_samples[rows], list(SAMPLES))
                    & np.isin(final_labels[rows], CELL_TYPES)
                )
                if not valid.any():
                    continue
                rows = rows[valid]
                source = normalize_log1p(
                    csr_rows(raw_group, source_rows[rows], initial.n_vars)
                )[:, source_positions]
                for cell_type in CELL_TYPES:
                    in_type = final_labels[rows] == cell_type
                    if in_type.any():
                        sums[cell_type] += np.asarray(source[in_type].sum(axis=0)).ravel()
                        counts[cell_type] += int(in_type.sum())
            neurog_centroids = np.vstack([sums[cell_type] / counts[cell_type] for cell_type in CELL_TYPES])
            panel_results[panel_name] = similarity_matrix(neurog_centroids, wt_centroids)

    for panel_name, (pearson, cosine) in panel_results.items():
        slug = "broad_shared" if panel_name.startswith("Broad") else "wt_hvg"
        pearson.to_csv(OUT / f"pooled_neurog2_{slug}_centroid_pearson.csv")
        cosine.to_csv(OUT / f"pooled_neurog2_{slug}_centroid_cosine.csv")
        save_plot(
            {f"{panel_name}: Pearson": pearson, f"{panel_name}: cosine": cosine},
            OUT / f"pooled_neurog2_{slug}_centroid_similarity_heatmap.png",
        )


if __name__ == "__main__":
    main()
