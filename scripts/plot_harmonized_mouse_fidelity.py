#!/usr/bin/env python3
"""Plot harmonized mouse per-cell fidelity distributions."""

from pathlib import Path
import argparse

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results" / "mouse_fidelity_harmonized"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pool-timepoints", action="store_true")
    args = parser.parse_args()
    scores = pd.read_csv(OUT_DIR / "per_cell_fidelity_scores.csv")
    hue_order = ["WT", "Neurog2_9SA_5weeks", "Neurog2_9SA_2mo"]
    stem = "per_cell_fidelity_by_sample"
    if args.pool_timepoints:
        treatment = scores["dataset"].eq("regenerated") & scores["sample"].isin(hue_order[1:])
        wt = scores["dataset"].eq("WT_heldout") & scores["sample"].eq("WT")
        scores = scores.loc[treatment | wt].copy()
        scores.loc[scores["dataset"].eq("regenerated"), "sample"] = "Neurog2-9SA (pooled)"
        hue_order = ["WT", "Neurog2-9SA (pooled)"]
        stem = "per_cell_fidelity_pooled_neurog2_vs_wt"
        summary = scores.groupby(["sample", "cell_type"], observed=True).agg(
            n_cells=("pearson_fidelity", "size"),
            pearson_mean=("pearson_fidelity", "mean"),
            pearson_median=("pearson_fidelity", "median"),
            cosine_mean=("cosine_fidelity", "mean"),
            cosine_median=("cosine_fidelity", "median"),
        )
        summary.to_csv(OUT_DIR / f"{stem}_summary.csv")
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
            hue_order=hue_order,
            cut=0,
            inner="quartile",
            ax=ax,
        )
        ax.set_title(metric.replace("_", " ").title())
        ax.set_xlabel("Cell type")
        ax.set_ylabel("Fidelity to WT centroid")
        if args.pool_timepoints:
            ax.legend(title=None, loc="lower right", frameon=False)
    out = OUT_DIR / f"{stem}.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    fig.savefig(OUT_DIR / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)
    print(out)


if __name__ == "__main__":
    main()
