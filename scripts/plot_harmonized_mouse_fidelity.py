#!/usr/bin/env python3
"""Plot harmonized mouse per-cell fidelity distributions."""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results" / "mouse_fidelity_harmonized"


def main() -> None:
    scores = pd.read_csv(OUT_DIR / "per_cell_fidelity_scores.csv")
    long = scores.melt(
        id_vars=["dataset", "sample", "cell_type"],
        value_vars=["pearson_fidelity", "cosine_fidelity"],
        var_name="metric",
        value_name="fidelity",
    )
    fig, axes = plt.subplots(1, 2, figsize=(15, 5), constrained_layout=True)
    for ax, metric in zip(axes, ["pearson_fidelity", "cosine_fidelity"]):
        subset = long[long["metric"].eq(metric)]
        sns.violinplot(
            data=subset,
            x="cell_type",
            y="fidelity",
            hue="sample",
            order=["AC", "BC", "Cones", "MG", "Rod"],
            hue_order=["WT", "Neurog2_9SA_5weeks", "Neurog2_9SA_2mo"],
            cut=0,
            inner="quartile",
            ax=ax,
        )
        ax.set_title(metric.replace("_", " ").title())
        ax.set_xlabel("Cell type")
        ax.set_ylabel("Fidelity to WT centroid")
    out = OUT_DIR / "per_cell_fidelity_by_sample.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
