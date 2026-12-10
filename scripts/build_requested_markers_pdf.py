#!/usr/bin/env python3
"""Package the requested synaptic/proliferation figures for review."""
from pathlib import Path

import pymupdf
from PIL import Image
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen import canvas


ROOT = Path(__file__).resolve().parents[1]
FIGURE_DIR = ROOT / "results/revision_synaptic_proliferation"
OUTPUT = ROOT / "output/pdf/neurog2_synaptic_proliferation_figures.pdf"
FIGURES = [
    (
        "Synaptic markers across cell types",
        "synaptic_markers_dotplot_pooled",
        "Pooled Neurog2-9SA at 5 weeks and 2 months; 30,776 cells. Control and WT excluded.",
        "Dot area: fraction of cells with >0 UMI. Color: mean log1p CP10K across all cells in each group.",
    ),
    (
        "Synaptic markers by timepoint",
        "synaptic_markers_dotplot_by_timepoint",
        "Neurog2-9SA: 20,553 cells at 5 weeks and 10,223 cells at 2 months.",
        "Both timepoints use the same expression color scale and dot-size scale.",
    ),
    (
        "Mki67 and Cdk1 expression on UMAP",
        "proliferation_umap_pooled",
        "Pooled Neurog2-9SA: Mki67 detected in 37/30,776 cells (0.12%); Cdk1 in 120 (0.39%).",
        "Gray: background cells; larger colored points: >0 UMI. Rare detection does not establish absence of proliferation.",
    ),
    (
        "Mki67 and Cdk1 expression by timepoint",
        "proliferation_umap_by_timepoint",
        "Original UMAP coordinates; each gene has the same color scale across both timepoints.",
        "Color shows log1p CP10K without percentile clipping. Control and WT excluded.",
    ),
]


def main():
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    pdf = canvas.Canvas(str(OUTPUT), pageCompression=1)
    pdf.setTitle("Neurog2-9SA - Synaptic and Proliferation Marker Figures")
    for number, (title, stem, caption, note) in enumerate(FIGURES, 1):
        path = FIGURE_DIR / f"{stem}.png"
        with Image.open(path) as image:
            iw, ih = image.size
        width = 1000 if iw > ih else 780
        height = max(580, (width - 64) * ih / iw + 154)
        pdf.setPageSize((width, height))
        pdf.setFont("Helvetica", 10)
        pdf.setFillColorRGB(0.3, 0.3, 0.3)
        pdf.drawString(32, height - 28, "NEUROG2-9SA | REQUESTED MARKER FIGURES")
        pdf.setFillColorRGB(0.08, 0.08, 0.08)
        pdf.setFont("Helvetica-Bold", 18)
        pdf.drawString(32, height - 55, title)
        pdf.setFont("Helvetica", 10)
        pdf.drawString(32, height - 77, caption)
        pdf.drawString(32, height - 92, note)
        scale = min((width - 64) / iw, (height - 154) / ih)
        image_width, image_height = iw * scale, ih * scale
        pdf.drawImage(ImageReader(str(path)), (width-image_width)/2, 40+(height-154-image_height)/2,
                      width=image_width, height=image_height)
        pdf.setFont("Helvetica", 8)
        pdf.setFillColorRGB(0.35, 0.35, 0.35)
        pdf.drawString(32, 20, f"{stem}.png")
        pdf.drawRightString(width - 32, 20, f"{number} / {len(FIGURES)}")
        pdf.showPage()
    pdf.save()

    preview = ROOT / "tmp/pdfs/neurog2_requested_markers"
    preview.mkdir(parents=True, exist_ok=True)
    with pymupdf.open(OUTPUT) as document:
        assert len(document) == 4
        for index, page in enumerate(document, 1):
            assert page.get_images()
            assert FIGURES[index-1][0] in page.get_text()
            page.get_pixmap(matrix=pymupdf.Matrix(0.9, 0.9)).save(preview / f"page-{index}.png")
    print(f"Created and rendered 4 pages: {OUTPUT}")


if __name__ == "__main__":
    main()
