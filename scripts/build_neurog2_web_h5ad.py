#!/usr/bin/env python3
"""Build a web-visualization H5AD with final annotations and recovered counts."""
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from scipy import sparse

from mouse_fidelity_harmonized_counts import COUNTS, FINAL, csr_rows, normalize_log1p


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "neurog2_web_visualization.h5ad"
CHUNK_SIZE = 128


def prepare_resizable_csr(group, n_rows):
    """Replace empty AnnData CSR arrays with appendable arrays."""
    for name in ("data", "indices"):
        del group[name]
    group.create_dataset("data", shape=(0,), maxshape=(None,), chunks=(1_000_000,), dtype=np.float32)
    group.create_dataset("indices", shape=(0,), maxshape=(None,), chunks=(1_000_000,), dtype=np.int32)
    group["indptr"][:] = 0
    assert group["indptr"].shape == (n_rows + 1,)


def append_csr(group, matrix, row_start, data_offset):
    matrix = matrix.tocsr()
    next_offset = data_offset + matrix.nnz
    group["data"].resize((next_offset,))
    group["indices"].resize((next_offset,))
    group["data"][data_offset:next_offset] = matrix.data.astype(np.float32, copy=False)
    group["indices"][data_offset:next_offset] = matrix.indices.astype(np.int32, copy=False)
    group["indptr"][row_start + 1 : row_start + matrix.shape[0] + 1] = data_offset + matrix.indptr[1:]
    return next_offset


def main():
    if OUTPUT.exists():
        raise FileExistsError(f"Refusing to overwrite existing file: {OUTPUT}")

    final = sc.read_h5ad(FINAL, backed="r")
    source = sc.read_h5ad(COUNTS, backed="r")
    final_keys = final.obs["sample"].astype(str) + "|" + final.obs_names.astype(str)
    source_keys = source.obs["sample"].astype(str) + "|" + source.obs_names.astype(str)
    if not source_keys.is_unique:
        raise ValueError("Source sample/cell keys are not unique.")
    lookup = pd.Series(np.arange(source.n_obs), index=source_keys)
    source_rows = final_keys.map(lookup).fillna(-1).astype(int).to_numpy()
    keep = source_rows >= 0
    matched_source_rows = source_rows[keep]
    n_cells = int(keep.sum())
    n_genes = source.raw.n_vars

    obs = final.obs.iloc[np.flatnonzero(keep)].copy()
    obs["count_source_matched"] = True
    adata = AnnData(
        X=sparse.csr_matrix((n_cells, n_genes), dtype=np.float32),
        obs=obs,
        var=source.raw.var.copy(),
        obsm={"X_umap": np.asarray(final.obsm["X_umap"])[keep].copy()},
        layers={"counts": sparse.csr_matrix((n_cells, n_genes), dtype=np.float32)},
    )
    for color_key in ("celltype_colors", "leiden_colors"):
        if color_key in final.uns:
            adata.uns[color_key] = final.uns[color_key]
    adata.uns["web_visualization"] = {
        "description": "Final Neurog2 annotations and UMAP paired with recovered count-level expression.",
        "X": "Library-size normalized to 10,000 counts per cell, then log1p transformed. Use for display and standard marker plots; do not normalize or log-transform again.",
        "counts_layer": "layers['counts'] contains recovered UMI counts from the predecessor Neurog2 object. Use for count-aware differential-expression tools.",
        "cell_matching": f"{n_cells} final cells had exact sample-plus-cell-ID matches to the count source. {int((~keep).sum())} unmatched final cells were excluded.",
        "source_final_annotations": str(FINAL.name),
        "source_counts": str(COUNTS),
    }
    adata.write_h5ad(OUTPUT, compression="gzip")

    with h5py.File(OUTPUT, "r+") as output_file, h5py.File(COUNTS, "r") as source_file:
        x_group = output_file["X"]
        counts_group = output_file["layers"]["counts"]
        prepare_resizable_csr(x_group, n_cells)
        prepare_resizable_csr(counts_group, n_cells)
        raw_group = source_file["raw"]["X"]
        x_offset = counts_offset = 0
        for start in range(0, n_cells, CHUNK_SIZE):
            end = min(start + CHUNK_SIZE, n_cells)
            counts = csr_rows(raw_group, matched_source_rows[start:end], n_genes)
            normalized = normalize_log1p(counts)
            counts_offset = append_csr(counts_group, counts, start, counts_offset)
            x_offset = append_csr(x_group, normalized, start, x_offset)

    final.file.close()
    source.file.close()
    print(f"Wrote {OUTPUT}")
    print(f"Cells: {n_cells}; genes: {n_genes}; unmatched final cells excluded: {int((~keep).sum())}")


if __name__ == "__main__":
    main()
