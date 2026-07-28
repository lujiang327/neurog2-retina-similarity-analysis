#!/usr/bin/env python3
"""Plot WT versus pooled Neurog2 harmonized fidelity by cell type."""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results" / "mouse_fidelity_harmonized"
CELL_TYPES = ["AC", "BC", "Cones", "MG", "Rod"]


def main() -> None:
    scores = pd.read_csv(OUT_DIR / "per_cell_fidelity_scores.csv")
    scores["pooled_group"] = scores["dataset"].map(
        {"WT_heldout": "WT held-out", "regenerated": "Neurog2-9SA pooled"}
    )
    summary = (
        scores.groupby(["pooled_group", "cell_type"], as_index=False)[
            ["pearson_fidelity", "cosine_fidelity"]
        ]
        .median()
    )
    summary.to_csv(OUT_DIR / "pooled_neurog2_fidelity_heatmap_values.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(10, 5), constrained_layout=True)
    for ax, metric, title in zip(
        axes,
        ["pearson_fidelity", "cosine_fidelity"],
        ["Median Pearson fidelity", "Median cosine fidelity"],
    ):
        values = summary.pivot(index="cell_type", columns="pooled_group", values=metric)
        values = values.reindex(index=CELL_TYPES, columns=["WT held-out", "Neurog2-9SA pooled"])
        sns.heatmap(values, annot=True, fmt=".2f", cmap="YlGnBu", vmin=0, vmax=1, linewidths=0.5, cbar_kws={"label": "Fidelity"}, ax=ax)
        ax.set_title(title)
        ax.set_xlabel("")
        ax.set_ylabel("Cell type")
    out = OUT_DIR / "pooled_neurog2_fidelity_heatmap.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
