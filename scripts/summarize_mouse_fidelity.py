#!/usr/bin/env python3
"""Merge resumable mouse fidelity chunks into final tables and a violin plot."""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results" / "mouse_fidelity"
TARGET_SAMPLES = {"Neurog2_9SA_5weeks", "Neurog2_9SA_2mo"}


def main() -> None:
    regenerated = pd.concat(
        [pd.read_csv(path) for path in sorted(OUT_DIR.glob("regenerated_scores_*.csv"))],
        ignore_index=True,
    )
    regenerated = regenerated[regenerated["sample"].isin(TARGET_SAMPLES)].copy()
    wt_heldout = pd.read_csv(OUT_DIR / "wt_heldout_scores.csv")
    scores = pd.concat([wt_heldout, regenerated], ignore_index=True)
    scores.to_csv(OUT_DIR / "per_cell_fidelity_scores.csv", index=False)

    summary = scores.groupby(["dataset", "sample", "cell_type"], as_index=False).agg(
        n_cells=("cell_id", "size"),
        pearson_mean=("pearson_fidelity", "mean"),
        pearson_median=("pearson_fidelity", "median"),
        cosine_mean=("cosine_fidelity", "mean"),
        cosine_median=("cosine_fidelity", "median"),
    )
    summary.to_csv(OUT_DIR / "per_cell_fidelity_summary.csv", index=False)

    long = scores.melt(
        id_vars=["dataset", "sample", "cell_type"],
        value_vars=["pearson_fidelity", "cosine_fidelity"],
        var_name="metric",
        value_name="fidelity",
    )
    fig, axes = plt.subplots(1, 2, figsize=(15, 5), constrained_layout=True)
    for ax, metric in zip(axes, ["pearson_fidelity", "cosine_fidelity"]):
        subset = long[long["metric"] == metric]
        sns.violinplot(data=subset, x="cell_type", y="fidelity", hue="sample", cut=0, inner="quartile", ax=ax)
        ax.set_title(metric.replace("_", " ").title())
        ax.set_xlabel("Cell type")
    fig.savefig(OUT_DIR / "per_cell_fidelity_by_sample.png", dpi=220, bbox_inches="tight")
    print(f"Wrote final fidelity outputs to {OUT_DIR}")


if __name__ == "__main__":
    main()
