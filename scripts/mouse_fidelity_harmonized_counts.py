#!/usr/bin/env python3
"""Per-cell fidelity after harmonizing WT and Neurog2 to count-normalized log1p data."""
from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
WT = ROOT / "WT_annotated_leiden61_AC_corrected.h5ad"
FINAL = ROOT / "annotated_reclustered_refined_doubletsRemoved_threshold0.8_neurog2.h5ad"
COUNTS = Path("/Users/lujiang/Downloads/neurog2_h5ad/neurog2.h5ad")
OUT = ROOT / "results" / "mouse_fidelity_harmonized"
CELL_TYPES = ["AC", "BC", "Cones", "MG", "Rod"]
SAMPLES = {"Neurog2_9SA_5weeks", "Neurog2_9SA_2mo"}
TOP_GENES = 500


def normalize_log1p(matrix):
    matrix = matrix.astype(np.float32).tocsr()
    totals = np.asarray(matrix.sum(axis=1)).ravel()
    matrix = sparse.diags(np.divide(1e4, totals, out=np.zeros_like(totals), where=totals > 0)) @ matrix
    matrix.data = np.log1p(matrix.data)
    return matrix.tocsr()


def csr_rows(group, rows, n_cols):
    indptr = group["indptr"]
    data = group["data"]
    indices = group["indices"]
    pointers = [0]
    chunks_data, chunks_indices = [], []
    for row in rows:
        start, end = int(indptr[row]), int(indptr[row + 1])
        chunks_data.append(data[start:end])
        chunks_indices.append(indices[start:end])
        pointers.append(pointers[-1] + end - start)
    return sparse.csr_matrix((np.concatenate(chunks_data), np.concatenate(chunks_indices), np.array(pointers)), shape=(len(rows), n_cols))


def score(values, centroid):
    values = np.asarray(values, dtype=float)
    cosine = (values @ centroid) / (np.linalg.norm(values, axis=1) * np.linalg.norm(centroid))
    centered = values - values.mean(axis=1, keepdims=True)
    ref = centroid - centroid.mean()
    pearson = (centered @ ref) / (np.linalg.norm(centered, axis=1) * np.linalg.norm(ref))
    return pearson, cosine


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--end", type=int, default=None)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    final = sc.read_h5ad(FINAL, backed="r")
    initial = sc.read_h5ad(COUNTS, backed="r")
    wt = sc.read_h5ad(WT, backed="r")
    final_keys = final.obs["sample"].astype(str) + "|" + final.obs_names.astype(str)
    initial_keys = initial.obs["sample"].astype(str) + "|" + initial.obs_names.astype(str)
    lookup = pd.Series(np.arange(initial.n_obs), index=initial_keys)
    final_to_initial = final_keys.map(lookup).fillna(-1).astype(int).to_numpy()
    wt_raw_genes = pd.Index(wt.raw.var_names.astype(str))
    source_genes = pd.Index(initial.raw.var_names.astype(str))
    shared = wt_raw_genes.intersection(source_genes, sort=False)
    wt_shared = wt_raw_genes.get_indexer(shared)
    source_shared = source_genes.get_indexer(shared)
    wt_labels = wt.obs["celltype"].astype(str).to_numpy()
    final_labels = final.obs["celltype"].astype(str).to_numpy()
    final_samples = final.obs["sample"].astype(str).to_numpy()
    rng = np.random.default_rng(42)

    with h5py.File(WT, "r") as wtf, h5py.File(COUNTS, "r") as countsf:
        wtg = wtf["raw"]["X"]
        wt_raw = sparse.csr_matrix((wtg["data"][:], wtg["indices"][:], wtg["indptr"][:]), shape=(wt.n_obs, len(wt_raw_genes)))
        wt_raw = normalize_log1p(wt_raw)[:, wt_shared]
        specs, heldout_rows, gene_rows = {}, [], []
        for cell_type in CELL_TYPES:
            idx = np.flatnonzero(wt_labels == cell_type)
            shuffled = rng.permutation(idx)
            split = max(10, int(len(idx) * 0.7))
            ref, heldout = shuffled[:split], shuffled[split:]
            ref_x = wt_raw[ref]
            bg_x = wt_raw[np.flatnonzero(wt_labels != cell_type)]
            ref_mean = np.asarray(ref_x.mean(axis=0)).ravel()
            ref_frac = np.asarray((ref_x > 0).mean(axis=0)).ravel()
            bg_mean = np.asarray(bg_x.mean(axis=0)).ravel()
            logfc = np.log2((ref_mean + 1e-9) / (bg_mean + 1e-9))
            keep = np.flatnonzero((ref_frac >= 0.1) & (logfc >= 0.25))
            chosen = keep[np.argsort(logfc[keep])[::-1][:TOP_GENES]] if len(keep) >= 100 else np.argsort(ref_mean)[::-1][:TOP_GENES]
            source_pos = source_shared[chosen]
            order = np.argsort(source_pos)
            source_pos, centroid = source_pos[order], ref_mean[chosen][order]
            specs[cell_type] = (source_pos, centroid)
            h_p, h_c = score(wt_raw[heldout][:, chosen].toarray()[:, order], centroid)
            heldout_rows.extend({"dataset":"WT_heldout","sample":"WT","cell_type":cell_type,"pearson_fidelity":float(p),"cosine_fidelity":float(c)} for p,c in zip(h_p,h_c))
            gene_rows.extend({"cell_type":cell_type,"gene":gene,"rank":rank+1} for rank,gene in enumerate(shared[chosen][order]))

        start, end = args.start, min(args.end or final.n_obs, final.n_obs)
        rows = []
        group = countsf["raw"]["X"]
        for block_start in range(start, end, 128):
            block_end = min(block_start + 128, end)
            global_idx = np.arange(block_start, block_end)
            valid = (final_to_initial[global_idx] >= 0) & np.isin(final_samples[global_idx], list(SAMPLES)) & np.isin(final_labels[global_idx], CELL_TYPES)
            if not valid.any():
                continue
            use_idx = global_idx[valid]
            source = normalize_log1p(csr_rows(group, final_to_initial[use_idx], len(source_genes)))
            for cell_type, (positions, centroid) in specs.items():
                local = np.flatnonzero(final_labels[use_idx] == cell_type)
                if len(local) == 0: continue
                p, c = score(source[local][:, positions].toarray(), centroid)
                rows.extend({"cell_id":str(final.obs_names[use_idx[i]]),"dataset":"regenerated","sample":final_samples[use_idx[i]],"cell_type":cell_type,"pearson_fidelity":float(a),"cosine_fidelity":float(b)} for i,a,b in zip(local,p,c))
        pd.DataFrame(rows).to_csv(OUT / f"regenerated_{start}_{end}.csv", index=False)
        if start == 0:
            pd.DataFrame(heldout_rows).to_csv(OUT / "wt_heldout.csv", index=False)
            pd.DataFrame(gene_rows).to_csv(OUT / "wt_identity_gene_sets.csv", index=False)
            pd.DataFrame({"final_cells":[final.n_obs],"matched_count_cells":[int((final_to_initial>=0).sum())],"shared_genes":[len(shared)]}).to_csv(OUT / "provenance.csv", index=False)
    final.file.close(); initial.file.close(); wt.file.close()
    print(f"Wrote harmonized chunk {args.start}:{end}")


if __name__ == "__main__": main()
