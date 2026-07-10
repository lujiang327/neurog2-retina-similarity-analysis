#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_H5AD = PROJECT_ROOT / "data" / "raw" / "annotated_clustered_ddanalysed_doubletScores_0.5_neurog2.h5ad"
DEFAULT_OUT_DIR = PROJECT_ROOT / "results" / "candidate_figure_check"

EXPECTED_SAMPLE_COUNTS = {
    "control_2mo": 9701,
    "Neurog2_9SA_5weeks": 27732,
    "Neurog2_9SA_2mo": 11486,
}

REFERENCE_FINAL_PLOTS_COUNTS = {
    "control_2mo": 8818,
    "Neurog2_9SA_5weeks": 20691,
    "Neurog2_9SA_2mo": 10255,
}

EXPECTED_CELL_TYPES = ["MG", "MGPC", "BC", "AC", "Rod", "Cones"]

MARKER_GROUPS = {
    "MG": ["Rlbp1", "Slc1a3"],
    "MGPC": ["Ascl1"],
    "BC": ["Cabp5", "Isl1", "Scgn"],
    "AC": ["Gad2", "Tfap2a", "Calb1", "Chat"],
    "Rod": ["Rho"],
    "Cones": ["Arr3", "Gnat2"],
    "Reporter / construct": ["GFP", "mScarlet3", "Neurog2"],
}

FEATURE_GENES = ["Ascl1", "Cabp5", "Isl1", "Scgn", "Gad2", "Tfap2a", "Calb1", "Chat"]


def resolve_path(path: Path) -> Path:
    return path if path.is_absolute() else PROJECT_ROOT / path


def unique_markers() -> list[str]:
    seen = set()
    markers = []
    for genes in MARKER_GROUPS.values():
        for gene in genes:
            if gene not in seen:
                markers.append(gene)
                seen.add(gene)
    return markers


def load_candidate(path: Path):
    adata = sc.read_h5ad(path, backed="r")
    missing = [key for key in ["sample"] if key not in adata.obs.columns]
    if missing:
        raise KeyError(f"{path.name} is missing required obs column(s): {', '.join(missing)}")
    if "X_umap" not in adata.obsm:
        raise KeyError(f"{path.name} is missing obsm['X_umap']")
    return adata


def get_expression(adata, gene: str) -> np.ndarray | None:
    if gene not in adata.var_names:
        return None
    x = adata[:, gene].X
    if hasattr(x, "toarray"):
        x = x.toarray()
    return np.asarray(x).reshape(-1).astype(float, copy=False)


def expression_limits(values: np.ndarray) -> tuple[float, float]:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return 0.0, 1.0
    lo, hi = np.nanpercentile(finite, [1, 99])
    if np.isclose(lo, hi):
        lo, hi = float(np.nanmin(finite)), float(np.nanmax(finite))
    if np.isclose(lo, hi):
        hi = lo + 1.0
    return float(lo), float(hi)


def plot_umap_categorical(ax, obs: pd.DataFrame, umap: np.ndarray, column: str, title: str, size: float):
    values = obs[column].astype("category")
    cats = list(values.cat.categories)
    palette = sns.color_palette("tab20", n_colors=max(20, len(cats)))
    for i, cat in enumerate(cats):
        mask = values == cat
        ax.scatter(umap[mask, 0], umap[mask, 1], s=size, linewidths=0, color=palette[i % len(palette)], label=str(cat))
    ax.set_title(title)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(False)
    ax.legend(markerscale=4, frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)


def save_overview_plots(adata, out_dir: Path, size: float):
    obs = adata.obs.copy()
    umap = np.asarray(adata.obsm["X_umap"])

    for column in ["sample", "celltype", "leiden"]:
        if column not in obs.columns:
            continue
        fig, ax = plt.subplots(figsize=(7.2, 5.5), constrained_layout=True)
        plot_umap_categorical(ax, obs, umap, column, f"Candidate UMAP by {column}", size)
        fig.savefig(out_dir / f"umap_by_{column}.png", dpi=220, bbox_inches="tight")
        plt.close(fig)

    if "celltype" not in obs.columns:
        return

    samples = list(obs["sample"].astype("category").cat.categories)
    fig, axes = plt.subplots(1, len(samples), figsize=(5.0 * len(samples), 4.6), squeeze=False, constrained_layout=True)
    for ax, sample in zip(axes.ravel(), samples):
        mask = obs["sample"].astype(str) == str(sample)
        plot_umap_categorical(ax, obs.loc[mask], umap[mask.to_numpy(), :], "celltype", str(sample), size)
        legend = ax.get_legend()
        if legend is not None:
            legend.remove()
    handles, labels = axes.ravel()[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, bbox_to_anchor=(1.01, 0.98), loc="upper left", fontsize=8)
    fig.savefig(out_dir / "umap_split_sample_by_celltype.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def save_feature_plots(adata, out_dir: Path, size: float):
    umap = np.asarray(adata.obsm["X_umap"])
    ncols = 2
    nrows = int(np.ceil(len(FEATURE_GENES) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(10, 4.6 * nrows), constrained_layout=True)
    for ax, gene in zip(axes.ravel(), FEATURE_GENES):
        values = get_expression(adata, gene)
        if values is None:
            ax.scatter(umap[:, 0], umap[:, 1], s=size, c="#d0d5dd", linewidths=0, alpha=0.5)
            ax.text(0.5, 0.5, f"{gene} missing", transform=ax.transAxes, ha="center", va="center")
        else:
            order = np.argsort(values)
            vmin, vmax = expression_limits(values)
            sca = ax.scatter(
                umap[order, 0],
                umap[order, 1],
                c=values[order],
                s=size,
                cmap="viridis",
                vmin=vmin,
                vmax=vmax,
                linewidths=0,
            )
            fig.colorbar(sca, ax=ax, fraction=0.046, pad=0.02)
        ax.set_title(gene)
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
        ax.set_aspect("equal", adjustable="datalim")
        ax.grid(False)
    for ax in axes.ravel()[len(FEATURE_GENES):]:
        ax.axis("off")
    fig.savefig(out_dir / "feature_umaps_panel_f_markers.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def marker_stats(adata) -> pd.DataFrame:
    obs = adata.obs.copy()
    rows = []
    for gene in unique_markers():
        values = get_expression(adata, gene)
        if values is None:
            rows.append({"gene": gene, "celltype": "ALL", "present": False, "mean_expression": np.nan, "fraction_positive": np.nan})
            continue
        celltypes = EXPECTED_CELL_TYPES if "celltype" in obs.columns else ["ALL"]
        for celltype in celltypes:
            mask = np.ones(adata.n_obs, dtype=bool) if celltype == "ALL" else obs["celltype"].astype(str).to_numpy() == celltype
            subset = values[mask]
            rows.append(
                {
                    "gene": gene,
                    "celltype": celltype,
                    "present": True,
                    "mean_expression": float(np.mean(subset)) if subset.size else np.nan,
                    "fraction_positive": float(np.mean(subset > 0)) if subset.size else np.nan,
                }
            )
    return pd.DataFrame(rows)


def compare_sample_counts(obs: pd.DataFrame, expected: dict[str, int]) -> pd.DataFrame:
    candidate_counts = obs["sample"].value_counts()
    comparison = pd.DataFrame(
        {
            "sample": list(expected),
            "reference_count": [expected[s] for s in expected],
            "candidate_count": [int(candidate_counts.get(s, 0)) for s in expected],
        }
    )
    comparison["delta"] = comparison["candidate_count"] - comparison["reference_count"]
    comparison["candidate_vs_reference_pct"] = (
        comparison["candidate_count"] / comparison["reference_count"] * 100
    ).round(1)
    return comparison


def write_report(
    adata,
    out_dir: Path,
    figure_sample_comparison: pd.DataFrame,
    final_sample_comparison: pd.DataFrame,
    celltype_counts: pd.Series,
    crosstab: pd.DataFrame,
    markers: pd.DataFrame,
):
    lines = [
        "# Candidate h5ad vs Neurog2 Figure Check",
        "",
        f"Input: `{adata.filename}`",
        f"Shape: **{adata.n_obs:,} cells x {adata.n_vars:,} genes**",
        "",
        "## Verdict",
    ]

    figure_total = sum(EXPECTED_SAMPLE_COUNTS.values())
    figure_delta = adata.n_obs - figure_total
    final_total = sum(REFERENCE_FINAL_PLOTS_COUNTS.values())
    final_delta = adata.n_obs - final_total
    has_celltypes = "celltype" in adata.obs.columns
    exact_celltypes = has_celltypes and set(celltype_counts.index.astype(str)) == set(EXPECTED_CELL_TYPES)
    all_markers_present = markers["present"].all()
    figure_sample_match = figure_sample_comparison["candidate_count"].sum() == figure_total
    final_sample_match = final_sample_comparison["candidate_count"].sum() == final_total

    if figure_sample_match and not has_celltypes and all_markers_present:
        lines.append(
            "This is an exact manuscript cell-count match and contains a stored UMAP. Its visual geometry must still be compared against the manuscript before treating it as the reconstruction source; cell-type annotation is also pending."
        )
    elif exact_celltypes and all_markers_present and not (figure_sample_match or final_sample_match):
        lines.append(
            "The file is biologically aligned with the figure annotations and marker set, but it is not an exact count match to either the initial manuscript UMAP stage or Sherine's final annotated plotting stage."
        )
    elif exact_celltypes and all_markers_present:
        lines.append("The file is strongly aligned with the figure metadata, marker set, and expected sample structure.")
    else:
        lines.append("The file only partially aligns with the figure; review the missing metadata, cell types, or markers below.")

    lines.extend(
        [
            "",
            "## Count Anchors: Manuscript Figure Target",
            "",
            f"- Reference total: {figure_total:,} cells",
            f"- Candidate total: {adata.n_obs:,} cells",
            f"- Delta: {figure_delta:+,} cells",
            "",
            figure_sample_comparison.to_markdown(index=False),
            "",
            "## Non-target Reference: Sherine Final Annotated Plots Stage",
            "",
            "These counts are from the local reference repo README section used with `plots.py` outputs such as `Reversed_stacked_bar_sample_by_celltype.png` and `dotplot_annotated_reclustered_refined_doubletsRemoved_threshold0.8_neurog2_markerGenes.png`.",
            "",
            f"- Reference total: {final_total:,} cells",
            f"- Candidate total: {adata.n_obs:,} cells",
            f"- Delta: {final_delta:+,} cells",
            "",
            final_sample_comparison.to_markdown(index=False),
            "",
            "## Cell Types",
            "",
            celltype_counts.rename_axis("celltype").reset_index(name="cells").to_markdown(index=False) if has_celltypes else "`celltype` is absent; annotate the existing Leiden clusters before generating panels C--E.",
            "",
            "## Sample x Cell Type Counts",
            "",
            crosstab.to_markdown() if has_celltypes else "Not available until annotation.",
            "",
            "## Marker Availability",
            "",
            markers.groupby("gene", as_index=False)["present"].all().to_markdown(index=False),
            "",
            "## Generated Plots",
            "",
            "- `umap_by_sample.png`",
            "- `umap_by_celltype.png` and `umap_split_sample_by_celltype.png` (when `celltype` is present)",
            "- `feature_umaps_panel_f_markers.png`",
            "",
            "Marker expression table: `marker_stats_by_celltype.csv`",
        ]
    )
    (out_dir / "candidate_vs_figure_report.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", type=Path, default=DEFAULT_H5AD)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--size", type=float, default=2.0)
    args = parser.parse_args()

    h5ad = resolve_path(args.h5ad)
    out_dir = resolve_path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams["figure.dpi"] = 120
    plt.rcParams["savefig.dpi"] = 220
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42

    adata = load_candidate(h5ad)
    obs = adata.obs.copy()

    figure_sample_comparison = compare_sample_counts(obs, EXPECTED_SAMPLE_COUNTS).rename(
        columns={
            "reference_count": "figure_count",
            "candidate_vs_reference_pct": "candidate_vs_figure_pct",
        }
    )
    final_sample_comparison = compare_sample_counts(obs, REFERENCE_FINAL_PLOTS_COUNTS).rename(
        columns={
            "reference_count": "reference_final_count",
            "candidate_vs_reference_pct": "candidate_vs_reference_final_pct",
        }
    )

    if "celltype" in obs.columns:
        celltype_counts = obs["celltype"].value_counts().reindex(EXPECTED_CELL_TYPES)
        crosstab = pd.crosstab(obs["sample"], obs["celltype"]).reindex(columns=EXPECTED_CELL_TYPES, fill_value=0)
        ratios = crosstab.div(crosstab.sum(axis=1), axis=0)
    else:
        celltype_counts = pd.Series(dtype="int64")
        crosstab = pd.DataFrame()
        ratios = pd.DataFrame()
    markers = marker_stats(adata)

    figure_sample_comparison.to_csv(out_dir / "sample_count_comparison.csv", index=False)
    final_sample_comparison.to_csv(out_dir / "reference_final_sample_count_comparison.csv", index=False)
    celltype_counts.rename("cells").to_csv(out_dir / "celltype_counts.csv")
    crosstab.to_csv(out_dir / "sample_celltype_counts.csv")
    ratios.to_csv(out_dir / "sample_celltype_fractions.csv")
    markers.to_csv(out_dir / "marker_stats_by_celltype.csv", index=False)

    save_overview_plots(adata, out_dir, args.size)
    save_feature_plots(adata, out_dir, args.size)
    write_report(adata, out_dir, figure_sample_comparison, final_sample_comparison, celltype_counts, crosstab, markers)

    adata.file.close()
    print(f"Wrote report and plots to {out_dir}")


if __name__ == "__main__":
    main()
