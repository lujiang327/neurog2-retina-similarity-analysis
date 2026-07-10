#!/usr/bin/env python3
"""Create an auditable WT copy with Leiden 61 relabeled from BC to AC."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import scanpy as sc


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "WT_annotated.h5ad"
OUTPUT = ROOT / "WT_annotated_leiden61_AC_corrected.h5ad"
TARGET_LEIDEN = "61"


def main() -> None:
    adata = sc.read_h5ad(SOURCE)
    cluster_mask = adata.obs["leiden"].astype(str) == TARGET_LEIDEN
    original_labels = adata.obs.loc[cluster_mask, "celltype"].astype(str)

    if not cluster_mask.any():
        raise ValueError(f"No Leiden {TARGET_LEIDEN} cells found.")
    if not original_labels.eq("BC").all():
        raise ValueError("Leiden 61 is not uniformly labeled BC; refusing partial relabel.")

    categories = list(adata.obs["celltype"].cat.categories) if pd.api.types.is_categorical_dtype(adata.obs["celltype"]) else sorted(adata.obs["celltype"].astype(str).unique())
    labels = adata.obs["celltype"].astype(str).copy()
    labels.loc[cluster_mask] = "AC"
    adata.obs["celltype"] = pd.Categorical(labels, categories=categories, ordered=True)
    adata.obs["celltype_before_leiden61_correction"] = original_labels.reindex(adata.obs_names).fillna(adata.obs["celltype"].astype(str)).astype("category")
    adata.uns["annotation_correction"] = {
        "description": "Relabeled all Leiden 61 cells from BC to AC after marker review.",
        "source_file": SOURCE.name,
        "target_leiden": TARGET_LEIDEN,
        "cells_relabelled": int(cluster_mask.sum()),
    }

    adata.write(OUTPUT, compression="gzip")
    print(f"Wrote {OUTPUT}")
    print(adata.obs["celltype"].value_counts().to_string())


if __name__ == "__main__":
    main()
