# Requested Neurog2-9SA marker plots

Prepared for Thanh's request: synaptic-marker expression across cell types and Mki67/Cdk1 expression on UMAP.

## Figures

- `synaptic_markers_dotplot_pooled.png` / `.svg`: all requested synaptic genes across MG, MGPC, AC, BC, Rod, and Cones; both treatment timepoints pooled.
- `synaptic_markers_dotplot_by_timepoint.png` / `.svg`: the same genes and cell types at 5 weeks and 2 months separately, using a common color scale across panels.
- `proliferation_umap_pooled.png` / `.svg`: Mki67 and Cdk1 on the supplied UMAP coordinates, pooled treatment cells.
- `proliferation_umap_by_timepoint.png` / `.svg`: separate timepoints with the same coordinates, axis limits, and per-gene color scales.

## Source and calculation

Source: `neurog2_web_visualization.h5ad`, with final annotations and original UMAP coordinates paired to recovered counts. Only `Neurog2_9SA_5weeks` and `Neurog2_9SA_2mo` were included. The mScarlet3 control and WT were excluded.

Included cells: 20,553 at 5 weeks and 10,223 at 2 months, for 30,776 total. This includes MGPC. Only final cells with exact matches to recovered counts are available in the source file.

The expression matrix `X` is already normalized to 10,000 counts per cell and log1p transformed. It was used directly with no further normalization, scaling, imputation, or gene-specific standardization. `layers['counts']` contains recovered UMI counts and was used to verify detection.

Dot area is proportional to the fraction of cells with >0 UMI. Dot color shows mean log1p CP10K expression over all cells in the cell-type group, including zeros. Gene order follows the request: Syp, Sv2a, Sv2b, Bsn, Dlg4, Ctbp2, Slc17a7, Slc32a1. No minimum dot size is imposed, so very low detection appears as a tiny dot or no dot.

For UMAPs, gray points are background cells. Marker-positive cells are overlaid as larger colored points so rare detections remain visible. Color shows log1p CP10K, with no percentile clipping; each gene has its own scale, shared across timepoints. Coordinates were not recomputed.

## Proliferation-marker detection

| Group | Cells | Mki67 detected | Cdk1 detected |
| --- | ---: | ---: | ---: |
| 5 weeks | 20,553 | 20 (0.097%) | 70 (0.341%) |
| 2 months | 10,223 | 17 (0.166%) | 50 (0.489%) |
| Pooled | 30,776 | 37 (0.120%) | 120 (0.390%) |

One pooled cell has detectable counts for both genes. These results show rare detectable Mki67/Cdk1 expression in the captured cells at these collection timepoints. Expression is not entirely absent, and these two transcript measurements alone cannot establish absence of proliferation or exclude earlier proliferation.

## Tables and reproduction

- `marker_expression_summary.csv`: means, detection counts/fractions, cell counts, and maximum UMI values by cell type and timepoint, including pooled and all-cell summaries.
- `proliferation_detection_summary.csv`: the Mki67/Cdk1 subset of that table.
- `proliferation_marker_positive_cells.csv`: cell IDs, labels, sample, cluster, and expression for cells positive for either marker.

Reproduce from the project root:

```bash
.conda/envs/neurog2-retina/bin/python scripts/plot_revision_requested_markers.py
```

Output plots were visually inspected. Normalized-expression detection agreed with raw-count detection for all requested genes, and the extracted counts were integer-valued.
