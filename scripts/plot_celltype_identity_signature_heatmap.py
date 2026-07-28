#!/usr/bin/env python3
"""Plot WT-derived cell-type signature enrichment in pooled Neurog2 centroids."""
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy import sparse

from mouse_fidelity_harmonized_counts import COUNTS, FINAL, WT, csr_rows, normalize_log1p


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "mouse_fidelity_harmonized"
CELL_TYPES = ["AC", "BC", "Cones", "MG", "Rod"]
SAMPLES = {"Neurog2_9SA_5weeks", "Neurog2_9SA_2mo"}


def main():
    signatures = pd.read_csv(OUT / "wt_identity_gene_sets.csv")
    genes = pd.Index(signatures["gene"].drop_duplicates())
    wt = sc.read_h5ad(WT, backed="r")
    final = sc.read_h5ad(FINAL, backed="r")
    initial = sc.read_h5ad(COUNTS, backed="r")
    wt_genes = pd.Index(wt.raw.var_names.astype(str))
    source_genes = pd.Index(initial.raw.var_names.astype(str))
    genes = genes[genes.isin(wt_genes) & genes.isin(source_genes)]
    wt_positions = wt_genes.get_indexer(genes)
    source_positions = source_genes.get_indexer(genes)

    initial_keys = initial.obs["sample"].astype(str) + "|" + initial.obs_names.astype(str)
    final_keys = final.obs["sample"].astype(str) + "|" + final.obs_names.astype(str)
    source_lookup = pd.Series(np.arange(initial.n_obs), index=initial_keys)
    source_rows = final_keys.map(source_lookup).fillna(-1).astype(int).to_numpy()
    labels = final.obs["celltype"].astype(str).to_numpy()
    samples = final.obs["sample"].astype(str).to_numpy()

    with h5py.File(WT, "r") as wt_file, h5py.File(COUNTS, "r") as counts_file:
        wt_group = wt_file["raw"]["X"]
        wt_matrix = sparse.csr_matrix(
            (wt_group["data"][:], wt_group["indices"][:], wt_group["indptr"][:]),
            shape=(wt.n_obs, wt.n_vars),
        )
        wt_matrix = normalize_log1p(wt_matrix)[:, wt_positions]
        wt_labels = wt.obs["celltype"].astype(str).to_numpy()
        wt_centroids = np.vstack([
            np.asarray(wt_matrix[wt_labels == cell_type].mean(axis=0)).ravel()
            for cell_type in CELL_TYPES
        ])

        sums = {cell_type: np.zeros(len(genes), dtype=float) for cell_type in CELL_TYPES}
        counts = {cell_type: 0 for cell_type in CELL_TYPES}
        raw_group = counts_file["raw"]["X"]
        for start in range(0, final.n_obs, 128):
            end = min(start + 128, final.n_obs)
            rows = np.arange(start, end)
            valid = (
                (source_rows[rows] >= 0)
                & np.isin(samples[rows], list(SAMPLES))
                & np.isin(labels[rows], CELL_TYPES)
            )
            if not valid.any():
                continue
            rows = rows[valid]
            matrix = normalize_log1p(
                csr_rows(raw_group, source_rows[rows], initial.n_vars)
            )[:, source_positions]
            for cell_type in CELL_TYPES:
                in_type = labels[rows] == cell_type
                if in_type.any():
                    sums[cell_type] += np.asarray(matrix[in_type].sum(axis=0)).ravel()
                    counts[cell_type] += int(in_type.sum())

    neurog_centroids = np.vstack([sums[cell_type] / counts[cell_type] for cell_type in CELL_TYPES])

    # Scale each gene using variation among WT cell-type centroids. This removes genes
    # shared by all retinal cell types and preserves WT-specific identity signal.
    gene_mean = wt_centroids.mean(axis=0)
    gene_sd = wt_centroids.std(axis=0)
    gene_sd[gene_sd == 0] = 1.0
    neurog_z = (neurog_centroids - gene_mean) / gene_sd

    enrichment = pd.DataFrame(index=CELL_TYPES, columns=CELL_TYPES, dtype=float)
    pearson = pd.DataFrame(index=CELL_TYPES, columns=CELL_TYPES, dtype=float)
    cosine = pd.DataFrame(index=CELL_TYPES, columns=CELL_TYPES, dtype=float)
    for target_type in CELL_TYPES:
        signature_genes = pd.Index(signatures.loc[signatures["cell_type"] == target_type, "gene"])
        positions = genes.get_indexer(signature_genes)
        positions = positions[positions >= 0]
        enrichment[target_type] = neurog_z[:, positions].mean(axis=1)
        wt_profile = wt_centroids[CELL_TYPES.index(target_type), positions]
        for source_index, source_type in enumerate(CELL_TYPES):
            neurog_profile = neurog_centroids[source_index, positions]
            pearson.loc[source_type, target_type] = np.corrcoef(neurog_profile, wt_profile)[0, 1]
            cosine.loc[source_type, target_type] = (
                neurog_profile @ wt_profile
                / (np.linalg.norm(neurog_profile) * np.linalg.norm(wt_profile))
            )
    enrichment.to_csv(OUT / "pooled_neurog2_identity_signature_enrichment.csv")
    pearson.to_csv(OUT / "pooled_neurog2_identity_signature_pearson.csv")
    cosine.to_csv(OUT / "pooled_neurog2_identity_signature_cosine.csv")

    fig, ax = plt.subplots(figsize=(6.2, 5.2), constrained_layout=True)
    sns.heatmap(
        enrichment,
        annot=True,
        fmt=".2f",
        cmap="RdBu_r",
        center=0,
        linewidths=0.5,
        cbar_kws={"label": "WT signature enrichment (z-score)"},
        ax=ax,
    )
    ax.set_xlabel("WT-derived identity signature")
    ax.set_ylabel("Pooled Neurog2 annotation")
    ax.set_title("Cell-type identity signature enrichment")
    fig.savefig(OUT / "pooled_neurog2_identity_signature_heatmap.png", dpi=220, bbox_inches="tight")

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    for ax, values, title in zip(
        axes,
        [pearson, cosine],
        ["Pearson: target-specific WT gene panels", "Cosine: target-specific WT gene panels"],
    ):
        sns.heatmap(values, annot=True, fmt=".2f", cmap="YlGnBu", vmin=0, vmax=1, linewidths=0.5, ax=ax)
        ax.set_xlabel("WT target identity (its 500-gene panel)")
        ax.set_ylabel("Pooled Neurog2 annotation")
        ax.set_title(title)
    fig.savefig(
        OUT / "pooled_neurog2_identity_signature_similarity_heatmap.png",
        dpi=220,
        bbox_inches="tight",
    )


if __name__ == "__main__":
    main()
