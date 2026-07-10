#!/usr/bin/env python3
"""Calibrate mouse regenerated-cell fidelity to held-out WT distributions."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results" / "mouse_fidelity"
TARGET_SAMPLES = ["Neurog2_9SA_5weeks", "Neurog2_9SA_2mo"]
METRICS = ["pearson_fidelity", "cosine_fidelity"]


def main() -> None:
    scores = pd.read_csv(OUT_DIR / "per_cell_fidelity_scores.csv")
    wt = scores[scores["dataset"].eq("WT_heldout")].copy()
    regenerated = scores[
        scores["dataset"].eq("regenerated") & scores["sample"].isin(TARGET_SAMPLES)
    ].copy()

    calibration_rows = []
    for cell_type, group in wt.groupby("cell_type", observed=True):
        for metric in METRICS:
            values = np.sort(group[metric].dropna().to_numpy())
            mean = float(values.mean())
            std = float(values.std(ddof=1))
            calibration_rows.append(
                {"cell_type": cell_type, "metric": metric, "wt_n": len(values), "wt_mean": mean, "wt_std": std,
                 "wt_q05": float(np.quantile(values, 0.05)), "wt_q50": float(np.quantile(values, 0.50)), "wt_q95": float(np.quantile(values, 0.95))}
            )
            target = regenerated["cell_type"].eq(cell_type)
            raw = regenerated.loc[target, metric].to_numpy()
            regenerated.loc[target, f"{metric}_wt_percentile"] = np.searchsorted(values, raw, side="right") / len(values)
            regenerated.loc[target, f"{metric}_wt_zscore"] = (raw - mean) / std if std > 0 else np.nan

    calibration = pd.DataFrame(calibration_rows)
    calibration.to_csv(OUT_DIR / "wt_heldout_calibration.csv", index=False)
    regenerated.to_csv(OUT_DIR / "per_cell_fidelity_wt_calibrated.csv", index=False)

    summary_rows = []
    for (sample, cell_type), group in regenerated.groupby(["sample", "cell_type"], observed=True):
        row = {"sample": sample, "cell_type": cell_type, "n_cells": len(group)}
        for metric in METRICS:
            row[f"{metric}_median"] = float(group[metric].median())
            row[f"{metric}_wt_percentile_median"] = float(group[f"{metric}_wt_percentile"].median())
            row[f"{metric}_wt_zscore_median"] = float(group[f"{metric}_wt_zscore"].median())
        summary_rows.append(row)
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(OUT_DIR / "per_cell_fidelity_wt_calibrated_summary.csv", index=False)

    long = regenerated.melt(
        id_vars=["sample", "cell_type"],
        value_vars=[f"{metric}_wt_percentile" for metric in METRICS],
        var_name="metric", value_name="WT_percentile",
    )
    fig, axes = plt.subplots(1, 2, figsize=(15, 5), constrained_layout=True)
    for ax, metric in zip(axes, [f"{metric}_wt_percentile" for metric in METRICS]):
        subset = long[long["metric"].eq(metric)]
        sns.violinplot(data=subset, x="cell_type", y="WT_percentile", hue="sample", cut=0, inner="quartile", ax=ax)
        ax.axhline(0.5, color="#475467", linewidth=1, linestyle="--")
        ax.set_ylim(-0.02, 1.02)
        ax.set_title(metric.replace("_wt_percentile", "").replace("_", " ").title() + " WT percentile")
        ax.set_xlabel("Cell type")
    fig.savefig(OUT_DIR / "per_cell_fidelity_wt_percentiles.png", dpi=220, bbox_inches="tight")
    print(f"Wrote WT-calibrated fidelity outputs to {OUT_DIR}")


if __name__ == "__main__":
    main()
