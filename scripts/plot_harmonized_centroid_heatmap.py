#!/usr/bin/env python3
"""Compare pooled Neurog2 and WT cell-type expression centroids."""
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


def similarity(x, y):
    cosine = (x @ y) / (np.linalg.norm(x) * np.linalg.norm(y))
    x, y = x - x.mean(), y - y.mean()
    pearson = (x @ y) / (np.linalg.norm(x) * np.linalg.norm(y))
    return pearson, cosine


def main():
    genes = pd.read_csv(OUT / "wt_identity_gene_sets.csv")["gene"].drop_duplicates()
    wt = sc.read_h5ad(WT, backed="r")
    final = sc.read_h5ad(FINAL, backed="r")
    initial = sc.read_h5ad(COUNTS, backed="r")
    wt_genes, source_genes = pd.Index(wt.raw.var_names.astype(str)), pd.Index(initial.raw.var_names.astype(str))
    genes = pd.Index(genes[genes.isin(wt_genes) & genes.isin(source_genes)])
    wt_positions, source_positions = wt_genes.get_indexer(genes), source_genes.get_indexer(genes)
    initial_keys = initial.obs["sample"].astype(str) + "|" + initial.obs_names.astype(str)
    final_keys = final.obs["sample"].astype(str) + "|" + final.obs_names.astype(str)
    lookup = pd.Series(np.arange(initial.n_obs), index=initial_keys)
    source_rows = final_keys.map(lookup).fillna(-1).astype(int).to_numpy()
    labels, samples = final.obs["celltype"].astype(str).to_numpy(), final.obs["sample"].astype(str).to_numpy()

    with h5py.File(WT, "r") as wtf, h5py.File(COUNTS, "r") as cf:
        group = wtf["raw"]["X"]
        wt_raw = sparse.csr_matrix((group["data"][:], group["indices"][:], group["indptr"][:]), shape=(wt.n_obs, wt.n_vars))
        wt_raw = normalize_log1p(wt_raw)[:, wt_positions]
        wt_labels = wt.obs["celltype"].astype(str).to_numpy()
        wt_centroids = {ct: np.asarray(wt_raw[wt_labels == ct].mean(axis=0)).ravel() for ct in CELL_TYPES}
        sums = {ct: np.zeros(len(genes), dtype=float) for ct in CELL_TYPES}
        counts = {ct: 0 for ct in CELL_TYPES}
        raw_group = cf["raw"]["X"]
        for start in range(0, final.n_obs, 128):
            end = min(start + 128, final.n_obs)
            rows = np.arange(start, end)
            valid = (source_rows[rows] >= 0) & np.isin(samples[rows], list(SAMPLES)) & np.isin(labels[rows], CELL_TYPES)
            if not valid.any():
                continue
            rows = rows[valid]
            matrix = normalize_log1p(csr_rows(raw_group, source_rows[rows], initial.n_vars))[:, source_positions]
            for ct in CELL_TYPES:
                local = labels[rows] == ct
                if local.any():
                    sums[ct] += np.asarray(matrix[local].sum(axis=0)).ravel()
                    counts[ct] += int(local.sum())
    regenerated_centroids = {ct: sums[ct] / counts[ct] for ct in CELL_TYPES}
    pearson = pd.DataFrame(index=CELL_TYPES, columns=CELL_TYPES, dtype=float)
    cosine = pearson.copy()
    for source_ct in CELL_TYPES:
        for wt_ct in CELL_TYPES:
            pearson.loc[source_ct, wt_ct], cosine.loc[source_ct, wt_ct] = similarity(regenerated_centroids[source_ct], wt_centroids[wt_ct])
    pearson.to_csv(OUT / "pooled_neurog2_vs_wt_centroid_pearson.csv")
    cosine.to_csv(OUT / "pooled_neurog2_vs_wt_centroid_cosine.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    for ax, values, title in zip(axes, [pearson, cosine], ["Centroid Pearson similarity", "Centroid cosine similarity"]):
        sns.heatmap(values, annot=True, fmt=".2f", cmap="YlGnBu", vmin=0, vmax=1, linewidths=.5, ax=ax)
        ax.set_xlabel("WT centroid")
        ax.set_ylabel("Pooled Neurog2 centroid")
        ax.set_title(title)
    out = OUT / "pooled_neurog2_vs_wt_centroid_heatmap.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
