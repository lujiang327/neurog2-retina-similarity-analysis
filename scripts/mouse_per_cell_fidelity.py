#!/usr/bin/env python3
"""Mouse retinal per-cell fidelity using corrected WT as the reference."""

from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
WT_PATH = ROOT / "WT_annotated_leiden61_AC_corrected.h5ad"
REGENERATED_PATH = ROOT / "annotated_reclustered_refined_doubletsRemoved_threshold0.8_neurog2.h5ad"
OUT_DIR = ROOT / "results" / "mouse_fidelity"
CELL_TYPES = ["AC", "BC", "Cones", "MG", "Rod"]
TARGET_SAMPLES = ["Neurog2_9SA_5weeks", "Neurog2_9SA_2mo"]
REFERENCE_FRACTION = 0.70
TOP_GENES = 500
BATCH_SIZE = 64
RNG = np.random.default_rng(42)


def mean_and_fraction(matrix):
    if sparse.issparse(matrix):
        return np.asarray(matrix.mean(axis=0)).ravel(), np.asarray((matrix > 0).mean(axis=0)).ravel()
    return np.asarray(matrix).mean(axis=0), (np.asarray(matrix) > 0).mean(axis=0)


def score(matrix: np.ndarray, centroid: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    matrix = np.asarray(matrix, dtype=float)
    centroid = np.asarray(centroid, dtype=float)
    cosine = (matrix @ centroid) / (np.linalg.norm(matrix, axis=1) * np.linalg.norm(centroid))
    centered = matrix - matrix.mean(axis=1, keepdims=True)
    centroid_centered = centroid - centroid.mean()
    pearson = (centered @ centroid_centered) / (np.linalg.norm(centered, axis=1) * np.linalg.norm(centroid_centered))
    return pearson, cosine


def read_dense_columns(dataset, row_indices: np.ndarray, column_indices: np.ndarray) -> np.ndarray:
    """Read a dense h5 dataset with one fancy index at a time to bound memory."""
    values = np.empty((len(row_indices), len(column_indices)), dtype=np.float32)
    for output_col, source_col in enumerate(column_indices):
        values[:, output_col] = dataset[:, int(source_col)][row_indices]
    return values


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--end", type=int, default=None)
    args = parser.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("Loading WT metadata and sparse raw expression...", flush=True)
    wt = sc.read_h5ad(WT_PATH, backed="r")
    regenerated = sc.read_h5ad(REGENERATED_PATH, backed="r")
    wt_labels = wt.obs["celltype"].astype(str).to_numpy()
    regenerated_labels = regenerated.obs["celltype"].astype(str).to_numpy()
    regenerated_samples = regenerated.obs["sample"].astype(str).to_numpy()

    wt_genes = pd.Index(wt.raw.var_names.astype(str))
    regenerated_genes = pd.Index(regenerated.raw.var_names.astype(str))
    common = wt_genes.intersection(regenerated_genes, sort=False)
    wt_common_idx = wt_genes.get_indexer(common)
    regenerated_common_idx = regenerated_genes.get_indexer(common)
    rows = []
    gene_sets = []
    calibration_rows = []

    with h5py.File(WT_PATH, "r") as wt_h5, h5py.File(REGENERATED_PATH, "r") as regenerated_h5:
        wt_raw_group = wt_h5["raw"]["X"]
        wt_raw = sparse.csr_matrix(
            (wt_raw_group["data"][:], wt_raw_group["indices"][:], wt_raw_group["indptr"][:]),
            shape=(len(wt.obs), len(wt_genes)),
        )
        raw_dataset = regenerated_h5["raw"]["X"]
        specifications = {}
        for cell_type in CELL_TYPES:
            print(f"Scoring {cell_type}...", flush=True)
            wt_idx = np.flatnonzero(wt_labels == cell_type)
            regenerated_idx = np.flatnonzero(
                (regenerated_labels == cell_type) & np.isin(regenerated_samples, TARGET_SAMPLES)
            )
            if wt_idx.size < 20 or regenerated_idx.size == 0:
                continue

            shuffled = RNG.permutation(wt_idx)
            n_reference = max(10, int(np.floor(shuffled.size * REFERENCE_FRACTION)))
            reference_idx, heldout_idx = shuffled[:n_reference], shuffled[n_reference:]
            reference = wt_raw[reference_idx][:, wt_common_idx]
            background = wt_raw[np.flatnonzero(wt_labels != cell_type)][:, wt_common_idx]
            ref_mean, ref_fraction = mean_and_fraction(reference)
            background_mean, _ = mean_and_fraction(background)
            log_fc = np.log2((ref_mean + 1e-9) / (background_mean + 1e-9))
            candidates = np.flatnonzero((ref_fraction >= 0.10) & (log_fc >= 0.25))
            if candidates.size < 100:
                candidates = np.argsort(ref_mean)[::-1][:TOP_GENES]
            else:
                candidates = candidates[np.argsort(log_fc[candidates])[::-1][:TOP_GENES]]

            gene_names = common[candidates]
            source_positions = regenerated_common_idx[candidates]
            order = np.argsort(source_positions)
            source_positions = source_positions[order]
            gene_names = gene_names[order]
            centroid = ref_mean[candidates][order]
            heldout = wt_raw[heldout_idx][:, wt_common_idx[candidates]].toarray()[:, order]
            heldout_pearson, heldout_cosine = score(heldout, centroid)

            specifications[cell_type] = {
                "source_positions": source_positions,
                "centroid": centroid,
            }
            rows.extend(
                {
                    "cell_id": str(cell_id), "dataset": "WT_heldout", "sample": "WT",
                    "cell_type": cell_type, "pearson_fidelity": float(p), "cosine_fidelity": float(c),
                }
                for cell_id, p, c in zip(wt.obs_names[heldout_idx], heldout_pearson, heldout_cosine)
            )
            gene_sets.extend({"cell_type": cell_type, "gene": gene, "rank": rank + 1} for rank, gene in enumerate(gene_names))
            calibration_rows.append({"cell_type": cell_type, "reference_cells": len(reference_idx), "heldout_wt_cells": len(heldout_idx), "regenerated_cells": len(regenerated_idx), "selected_genes": len(gene_names)})

        print("Streaming regenerated raw expression in row batches...", flush=True)
        end_limit = min(args.end or regenerated.n_obs, regenerated.n_obs)
        for start in range(args.start, end_limit, BATCH_SIZE):
            end = min(start + BATCH_SIZE, end_limit)
            batch = raw_dataset[start:end, :]
            batch_labels = regenerated_labels[start:end]
            for cell_type, specification in specifications.items():
                batch_samples = regenerated_samples[start:end]
                local = np.flatnonzero(
                    (batch_labels == cell_type) & np.isin(batch_samples, TARGET_SAMPLES)
                )
                if local.size == 0:
                    continue
                values = batch[local][:, specification["source_positions"]]
                pearson, cosine = score(values, specification["centroid"])
                for local_idx, p, c in zip(local, pearson, cosine):
                    global_idx = start + int(local_idx)
                    rows.append(
                        {
                            "cell_id": str(regenerated.obs_names[global_idx]),
                            "dataset": "regenerated",
                            "sample": regenerated_samples[global_idx],
                            "cell_type": cell_type,
                            "pearson_fidelity": float(p),
                            "cosine_fidelity": float(c),
                        }
                    )
            if start % (BATCH_SIZE * 100) == 0:
                print(f"  processed {end:,}/{regenerated.n_obs:,} regenerated cells", flush=True)

    scores = pd.DataFrame(rows)
    if args.start != 0 or end_limit != regenerated.n_obs:
        partial = scores[scores["dataset"].eq("regenerated")]
        partial.to_csv(OUT_DIR / f"regenerated_scores_{args.start}_{end_limit}.csv", index=False)
        if args.start == 0:
            scores[scores["dataset"].eq("WT_heldout")].to_csv(OUT_DIR / "wt_heldout_scores.csv", index=False)
            pd.DataFrame(gene_sets).to_csv(OUT_DIR / "wt_identity_gene_sets.csv", index=False)
            pd.DataFrame(calibration_rows).to_csv(OUT_DIR / "fidelity_reference_metadata.csv", index=False)
        wt.file.close()
        regenerated.file.close()
        print(f"Wrote fidelity chunk {args.start}:{end_limit}")
        return
    scores.to_csv(OUT_DIR / "per_cell_fidelity_scores.csv", index=False)
    pd.DataFrame(gene_sets).to_csv(OUT_DIR / "wt_identity_gene_sets.csv", index=False)
    pd.DataFrame(calibration_rows).to_csv(OUT_DIR / "fidelity_reference_metadata.csv", index=False)
    summary = scores.groupby(["dataset", "sample", "cell_type"], as_index=False)[["pearson_fidelity", "cosine_fidelity"]].agg(["count", "mean", "median"]).reset_index()
    summary.columns = ["_".join(filter(None, col)).rstrip("_") for col in summary.columns]
    summary.to_csv(OUT_DIR / "per_cell_fidelity_summary.csv", index=False)

    plot = scores.melt(id_vars=["dataset", "sample", "cell_type"], value_vars=["pearson_fidelity", "cosine_fidelity"], var_name="metric", value_name="fidelity")
    fig, axes = plt.subplots(1, 2, figsize=(15, 5), constrained_layout=True)
    for ax, metric in zip(axes, ["pearson_fidelity", "cosine_fidelity"]):
        subset = plot[plot["metric"] == metric]
        sns.violinplot(data=subset, x="cell_type", y="fidelity", hue="sample", cut=0, inner="quartile", ax=ax)
        ax.set_title(metric.replace("_", " ").title())
        ax.set_xlabel("Cell type")
    fig.savefig(OUT_DIR / "per_cell_fidelity_by_sample.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    unmatched = sorted(set(regenerated_labels) - set(CELL_TYPES))
    (OUT_DIR / "README.md").write_text(
        "# Mouse Fidelity Run\n\n"
        "WT-heldout cells calibrate same-cell-type scores. Regenerated cells are scored to the corresponding WT centroid using up to 500 WT identity-enriched shared genes.\n\n"
        f"Shared scored cell types: {', '.join(CELL_TYPES)}.\n\n"
        f"Scored regenerated samples: {', '.join(TARGET_SAMPLES)}.\n\n"
        f"Unmatched regenerated cell types (not scored): {', '.join(unmatched) or 'none'}.\n",
        encoding="utf-8",
    )
    wt.file.close()
    regenerated.file.close()
    print(f"Wrote mouse fidelity results to {OUT_DIR}")


if __name__ == "__main__":
    main()
