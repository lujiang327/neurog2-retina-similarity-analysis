#!/usr/bin/env python3

from __future__ import annotations

import argparse
import base64
from datetime import datetime
import html
import mimetypes
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc


PROJECT_ROOT = Path(__file__).resolve().parents[1]
NEUROG2_H5AD = PROJECT_ROOT / "new_files" / "reclustered_refined_doubletsRemoved_threshold0.8_clustered_ddanalysed_doubletScores_0.5_neurog2.h5ad"
WT_H5AD = PROJECT_ROOT / "new_files" / "WT_annotated.h5ad"
DEFAULT_OUT_DIR = PROJECT_ROOT / "results" / "marker_review_new_files"

MARKER_GROUPS = {
    "Muller glia": ["Rlbp1", "Slc1a3", "Glul", "Lhx2", "Sox9", "Sox2", "Aqp4", "Hes5"],
    "MGPC / neurogenic": ["Ascl1", "Insm1", "Neurog2", "Neurod1", "Sox11", "Otx2", "Crx", "Atoh7"],
    "Bipolar cells": ["Otx2", "Cabp5", "Isl1", "Scgn", "Vsx2", "Grm6", "Prkca", "Trpm1"],
    "Amacrine cells": ["Gad1", "Gad2", "Tfap2a", "Tfap2b", "Calb1", "Calb2", "Pax6", "Elavl3", "Elavl4"],
    "Starburst AC": ["Chat", "Slc18a3", "Megf11"],
    "Photoreceptors": ["Rho", "Nrl", "Nr2e3", "Rom1", "Arr3", "Gnat2", "Opn1mw", "Opn1sw"],
    "RGC / other controls": ["Rbpms", "Pou4f1", "Sncg", "Nefl", "Lhx1", "Onecut1"],
    "Reporter / construct": ["GFP", "mScarlet3", "Neurog2"],
    "Proliferation": ["Mki67", "Cdk1", "Top2a", "Pcna"],
}


def ordered_markers() -> list[str]:
    seen = set()
    markers = []
    for genes in MARKER_GROUPS.values():
        for gene in genes:
            if gene not in seen:
                markers.append(gene)
                seen.add(gene)
    return markers


def load_backed(path: Path):
    adata = sc.read_h5ad(path, backed="r")
    if "X_umap" not in adata.obsm:
        raise KeyError(f"{path.name} does not contain obsm['X_umap']")
    return adata


def get_expression(adata, gene: str) -> np.ndarray | None:
    if gene not in adata.var_names:
        return None
    x = adata[:, gene].X
    if hasattr(x, "toarray"):
        x = x.toarray()
    values = np.asarray(x).reshape(-1)
    return values.astype(float, copy=False)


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


def draw_feature_panel(ax, adata, gene: str, title: str, size: float):
    umap = np.asarray(adata.obsm["X_umap"])
    values = get_expression(adata, gene)
    if values is None:
        ax.scatter(umap[:, 0], umap[:, 1], s=size, c="#d0d5dd", linewidths=0, alpha=0.5)
        ax.text(0.5, 0.5, f"{gene} not found", transform=ax.transAxes, ha="center", va="center", fontsize=11)
        ax.set_title(title)
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
        ax.set_aspect("equal", adjustable="datalim")
        ax.grid(False)
        return None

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
    ax.set_title(title)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(False)
    return sca


def save_marker_plot(plot_dir: Path, gene: str, neurog2, wt, size: float) -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), constrained_layout=True)
    sca1 = draw_feature_panel(axes[0], neurog2, gene, f"Neurog2: {gene}", size)
    sca2 = draw_feature_panel(axes[1], wt, gene, f"WT: {gene}", size)
    for ax, sca in zip(axes, [sca1, sca2]):
        if sca is not None:
            fig.colorbar(sca, ax=ax, fraction=0.046, pad=0.02)
    out = plot_dir / f"marker_{gene}.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return out


def save_metadata_umap(plot_dir: Path, name: str, adata, color: str, size: float) -> Path | None:
    if color not in adata.obs.columns:
        return None
    obs = adata.obs.copy()
    umap = np.asarray(adata.obsm["X_umap"])
    values = obs[color].astype("category")
    cats = list(values.cat.categories)
    cmap = plt.get_cmap("tab20", max(20, len(cats)))
    fig, ax = plt.subplots(figsize=(6.5, 5.2), constrained_layout=True)
    for i, cat in enumerate(cats):
        mask = values == cat
        ax.scatter(umap[mask, 0], umap[mask, 1], s=size, linewidths=0, label=str(cat), color=cmap(i % cmap.N))
    ax.set_title(f"{name}: {color}")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(False)
    ax.legend(markerscale=4, frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)
    out = plot_dir / f"{name.lower()}_by_{color}.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return out


def encode_image(path: Path) -> str:
    mime_type = mimetypes.guess_type(path.name)[0] or "image/png"
    encoded = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:{mime_type};base64,{encoded}"


def make_anchor(text: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in text)


def build_index(gene_to_plot: dict[str, Path], available: dict[str, set[str]]) -> str:
    blocks = []
    for group, genes in MARKER_GROUPS.items():
        links = []
        for gene in genes:
            if gene not in gene_to_plot:
                continue
            classes = []
            if gene not in available["Neurog2"] or gene not in available["WT"]:
                classes.append("partial")
            class_attr = f' class="{" ".join(classes)}"' if classes else ""
            links.append(f'<a href="#{make_anchor(gene)}"{class_attr}>{html.escape(gene)}</a>')
        if links:
            blocks.append(
                f"""
                <section class="marker-group">
                  <h2>{html.escape(group)}</h2>
                  <div class="gene-links">{" ".join(links)}</div>
                </section>
                """
            )
    return "\n".join(blocks)


def build_cards(gene_to_plot: dict[str, Path], available: dict[str, set[str]]) -> str:
    cards = []
    for gene in ordered_markers():
        path = gene_to_plot.get(gene)
        if path is None:
            continue
        status = []
        for dataset in ["Neurog2", "WT"]:
            status.append(f"{dataset}: {'present' if gene in available[dataset] else 'missing'}")
        cards.append(
            f"""
            <article class="plot-card" id="{make_anchor(gene)}">
              <h2>{html.escape(gene)}</h2>
              <img src="{encode_image(path)}" alt="{html.escape(gene)} marker UMAP" loading="lazy">
              <div class="plot-meta">
                <span>{html.escape(path.name)}</span>
                <span>{html.escape(' | '.join(status))}</span>
              </div>
            </article>
            """
        )
    return "\n".join(cards)


def build_summary(neurog2, wt) -> str:
    def counts(adata, col):
        if col not in adata.obs:
            return ""
        rows = []
        for key, value in adata.obs[col].value_counts().items():
            rows.append(f"<tr><td>{html.escape(str(key))}</td><td>{int(value):,}</td></tr>")
        return f"<h3>{html.escape(col)}</h3><table>{''.join(rows)}</table>"

    return f"""
      <section class="summary">
        <h2>Dataset Summary</h2>
        <p>Plots use stored UMAP coordinates and the stored expression matrix from each processed h5ad file. Color limits are clipped to the 1st and 99th percentiles within each dataset/gene panel.</p>
        <div class="summary-grid">
          <div>
            <h3>Neurog2</h3>
            <p>{neurog2.n_obs:,} cells x {neurog2.n_vars:,} genes</p>
            {counts(neurog2, "sample")}
            {counts(neurog2, "celltype")}
          </div>
          <div>
            <h3>WT</h3>
            <p>{wt.n_obs:,} cells x {wt.n_vars:,} genes</p>
            {counts(wt, "sample")}
            {counts(wt, "celltype")}
          </div>
        </div>
      </section>
    """


def write_html(output_html: Path, gene_to_plot: dict[str, Path], metadata_plots: list[Path], available: dict[str, set[str]], neurog2, wt):
    metadata_cards = "\n".join(
        f"""
        <article class="plot-card">
          <h2>{html.escape(path.stem)}</h2>
          <img src="{encode_image(path)}" alt="{html.escape(path.stem)}" loading="lazy">
          <div class="plot-meta"><span>{html.escape(path.name)}</span><span>embedded</span></div>
        </article>
        """
        for path in metadata_plots
    )
    content = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>Neurog2 Marker Review</title>
  <style>
    body {{ margin: 0; font-family: Arial, Helvetica, sans-serif; background: #f4f5f7; color: #1f2933; }}
    header {{ position: sticky; top: 0; z-index: 10; background: rgba(244,245,247,.96); border-bottom: 1px solid #d9dee7; padding: 12px 18px; }}
    h1 {{ margin: 0 0 4px 0; font-size: 22px; }}
    .note {{ margin: 0; color: #667085; font-size: 13px; }}
    .layout {{ display: grid; grid-template-columns: minmax(250px, 330px) minmax(0, 1fr); gap: 14px; padding: 14px; }}
    .index-panel {{ position: sticky; top: 76px; align-self: start; max-height: calc(100vh - 94px); overflow: auto; background: white; border: 1px solid #d9dee7; border-radius: 8px; padding: 10px; }}
    .marker-group {{ border-top: 1px solid #edf0f5; padding: 8px 0; }}
    .marker-group:first-child {{ border-top: 0; padding-top: 0; }}
    .marker-group h2 {{ margin: 0 0 5px 0; font-size: 12px; color: #344054; text-transform: uppercase; letter-spacing: .03em; }}
    .gene-links a {{ display: inline-block; margin: 0 6px 5px 0; color: #155db2; text-decoration: none; font-size: 12px; }}
    .gene-links a.partial {{ color: #a15c00; }}
    .plot-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(420px, 1fr)); gap: 10px; align-items: start; }}
    .plot-card, .summary {{ scroll-margin-top: 90px; background: white; border: 1px solid #d9dee7; border-radius: 8px; padding: 9px; min-width: 0; }}
    .plot-card h2, .summary h2 {{ margin: 0 0 7px 0; font-size: 15px; }}
    .plot-card:target h2 {{ display: inline-block; background: #ffd34d; box-shadow: 0 0 0 4px #fff7d1; border-radius: 5px; padding: 2px 5px; }}
    .plot-card img {{ display: block; width: 100%; height: auto; border: 1px solid #edf0f5; border-radius: 6px; background: white; }}
    .plot-meta {{ display: flex; justify-content: space-between; gap: 8px; margin-top: 6px; color: #667085; font-size: 11px; word-break: break-word; }}
    .summary {{ margin-bottom: 10px; }}
    .summary-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(250px, 1fr)); gap: 12px; }}
    table {{ border-collapse: collapse; width: 100%; font-size: 12px; }}
    td {{ border-bottom: 1px solid #edf0f5; padding: 3px 5px; }}
    td:last-child {{ text-align: right; }}
    .top-link {{ position: fixed; right: 16px; bottom: 16px; z-index: 20; background: #202938; color: white; padding: 8px 11px; border-radius: 999px; text-decoration: none; font-size: 12px; }}
    @media (max-width: 900px) {{ .layout {{ display: block; }} .index-panel {{ position: static; max-height: none; margin-bottom: 12px; }} .plot-grid {{ grid-template-columns: 1fr; }} }}
  </style>
</head>
<body id="top">
  <header>
    <h1>Neurog2 / WT Marker UMAP Review</h1>
    <p class="note">Generated {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}. Images are embedded in this single HTML file. Gene links in orange are missing from one dataset.</p>
  </header>
  <a class="top-link" href="#top">Top</a>
  <main class="layout">
    <aside class="index-panel">
      <h2>Gene Index</h2>
      {build_index(gene_to_plot, available)}
    </aside>
    <section>
      {build_summary(neurog2, wt)}
      <div class="plot-grid">
        {metadata_cards}
        {build_cards(gene_to_plot, available)}
      </div>
    </section>
  </main>
</body>
</html>
"""
    output_html.write_text(content, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--neurog2", type=Path, default=NEUROG2_H5AD)
    parser.add_argument("--wt", type=Path, default=WT_H5AD)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--size", type=float, default=2.0)
    args = parser.parse_args()

    out_dir = args.out_dir if args.out_dir.is_absolute() else PROJECT_ROOT / args.out_dir
    plot_dir = out_dir / "plots"
    output_html = out_dir / "marker_review.html"
    out_dir.mkdir(parents=True, exist_ok=True)
    plot_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42

    neurog2 = load_backed(args.neurog2)
    wt = load_backed(args.wt)

    available = {
        "Neurog2": set(neurog2.var_names),
        "WT": set(wt.var_names),
    }

    metadata_plots = []
    for dataset_name, adata in [("Neurog2", neurog2), ("WT", wt)]:
        for color in ["sample", "celltype"]:
            path = save_metadata_umap(plot_dir, dataset_name, adata, color, args.size)
            if path is not None:
                metadata_plots.append(path)

    gene_to_plot = {}
    for gene in ordered_markers():
        if gene in available["Neurog2"] or gene in available["WT"]:
            print(f"plotting {gene}")
            gene_to_plot[gene] = save_marker_plot(plot_dir, gene, neurog2, wt, args.size)
        else:
            print(f"skipping {gene}: not found in either dataset")

    write_html(output_html, gene_to_plot, metadata_plots, available, neurog2, wt)
    neurog2.file.close()
    wt.file.close()
    print(f"Wrote {output_html}")


if __name__ == "__main__":
    main()
