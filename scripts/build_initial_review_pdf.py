#!/usr/bin/env python3
"""Collect the selected existing study figures into a neutral review PDF."""
from pathlib import Path

import fitz
from PIL import Image
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen import canvas


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "output/pdf/neurog2_initial_figure_review.pdf"
FIGURES = [
    (
        "Neurog2 cell annotations and Leiden clusters",
        "results/manuscript_source_notebook/umap_celltype_and_leiden.png",
        "Final Neurog2 embedding, shown by broad cell type and Leiden cluster.",
    ),
    (
        "Centroid similarity: WT highly variable genes",
        "results/mouse_fidelity_harmonized/pooled_neurog2_wt_hvg_centroid_similarity_heatmap.png",
        "2,000 WT-selected HVGs; pooled 5-week and 2-month Neurog2 groups versus WT centroids.",
    ),
    (
        "Centroid similarity: broad shared-expression genes",
        "results/mouse_fidelity_harmonized/pooled_neurog2_broad_shared_centroid_similarity_heatmap.png",
        "8,647 shared expressed genes; pooled 5-week and 2-month Neurog2 groups versus WT centroids.",
    ),
    (
        "Per-cell fidelity by timepoint",
        "results/mouse_fidelity_harmonized/per_cell_fidelity_by_sample.png",
        "Cell-type-specific 500-gene panels; held-out WT, Neurog2 at 5 weeks, and Neurog2 at 2 months.",
    ),
    (
        "WT reference annotations",
        "results/wt_cluster61_annotation_check/WT_corrected_celltype_umap.png",
        "Corrected WT reference: 65 cells in Leiden cluster 61 were relabeled from BC to AC.",
    ),
    (
        "WT cluster 61: AC and BC marker expression",
        "results/wt_cluster61_annotation_check/cluster61_ac_bc_marker_umaps.png",
        "Saved marker-expression diagnostic used to review the WT cluster 61 annotation.",
    ),
]


def main():
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    pdf = canvas.Canvas(str(OUTPUT), pageCompression=1)
    pdf.setTitle("Neurog2 - Initial Figure Review")
    pdf.setAuthor("Neurog2 study analysis")
    for number, (title, filename, caption) in enumerate(FIGURES, 1):
        image_path = ROOT / filename
        with Image.open(image_path) as source:
            image_width, image_height = source.size
        page_width, page_height = (900, 650) if image_width / image_height > 1.3 else (700, 820)
        pdf.setPageSize((page_width, page_height))
        pdf.setFillColor(HexColor("#444444"))
        pdf.setFont("Helvetica", 10)
        pdf.drawString(32, page_height - 28, "NEUROG2  |  INITIAL FIGURE REVIEW")
        pdf.setFillColor(HexColor("#161616"))
        pdf.setFont("Helvetica-Bold", 18)
        pdf.drawString(32, page_height - 57, title)
        pdf.setFont("Helvetica", 10)
        pdf.drawString(32, page_height - 79, caption)
        area_width, area_height = page_width - 64, page_height - 145
        scale = min(area_width / image_width, area_height / image_height)
        width, height = image_width * scale, image_height * scale
        x = (page_width - width) / 2
        y = 48 + (area_height - height) / 2
        pdf.drawImage(ImageReader(str(image_path)), x, y, width=width, height=height)
        pdf.setFillColor(HexColor("#555555"))
        pdf.setFont("Helvetica", 8)
        pdf.drawString(32, 23, filename)
        pdf.drawRightString(page_width - 32, 23, f"{number} / {len(FIGURES)}")
        pdf.showPage()
    pdf.save()

    preview_dir = ROOT / "tmp/pdfs/neurog2_initial_review"
    preview_dir.mkdir(parents=True, exist_ok=True)
    with fitz.open(OUTPUT) as document:
        assert len(document) == len(FIGURES)
        for number, page in enumerate(document, 1):
            assert page.get_images(), f"Missing figure on page {number}"
            page.get_pixmap(matrix=fitz.Matrix(1, 1)).save(preview_dir / f"page-{number}.png")
    print(f"Created and rendered {len(FIGURES)} pages: {OUTPUT}")


if __name__ == "__main__":
    main()
