# Candidate h5ad vs Neurog2 Figure Check

Input: `/Users/lujiang/Downloads/neurog2_h5ad/clustered_ddanalysed_doubletScores_0.8_neurog2.h5ad`
Shape: **48,919 cells x 40,007 genes**

## Verdict
This is an exact manuscript cell-count match and contains a stored UMAP. Its visual geometry must still be compared against the manuscript before treating it as the reconstruction source; cell-type annotation is also pending.

## Count Anchors: Manuscript Figure Target

- Reference total: 48,919 cells
- Candidate total: 48,919 cells
- Delta: +0 cells

| sample             |   figure_count |   candidate_count |   delta |   candidate_vs_figure_pct |
|:-------------------|---------------:|------------------:|--------:|--------------------------:|
| control_2mo        |           9701 |              9701 |       0 |                       100 |
| Neurog2_9SA_5weeks |          27732 |             27732 |       0 |                       100 |
| Neurog2_9SA_2mo    |          11486 |             11486 |       0 |                       100 |

## Non-target Reference: Sherine Final Annotated Plots Stage

These counts are from the local reference repo README section used with `plots.py` outputs such as `Reversed_stacked_bar_sample_by_celltype.png` and `dotplot_annotated_reclustered_refined_doubletsRemoved_threshold0.8_neurog2_markerGenes.png`.

- Reference total: 39,764 cells
- Candidate total: 48,919 cells
- Delta: +9,155 cells

| sample             |   reference_final_count |   candidate_count |   delta |   candidate_vs_reference_final_pct |
|:-------------------|------------------------:|------------------:|--------:|-----------------------------------:|
| control_2mo        |                    8818 |              9701 |     883 |                                110 |
| Neurog2_9SA_5weeks |                   20691 |             27732 |    7041 |                                134 |
| Neurog2_9SA_2mo    |                   10255 |             11486 |    1231 |                                112 |

## Cell Types

`celltype` is absent; annotate the existing Leiden clusters before generating panels C--E.

## Sample x Cell Type Counts

Not available until annotation.

## Marker Availability

| gene      | present   |
|:----------|:----------|
| Arr3      | True      |
| Ascl1     | True      |
| Cabp5     | True      |
| Calb1     | True      |
| Chat      | True      |
| GFP       | True      |
| Gad2      | True      |
| Gnat2     | True      |
| Isl1      | True      |
| Neurog2   | True      |
| Rho       | True      |
| Rlbp1     | True      |
| Scgn      | True      |
| Slc1a3    | True      |
| Tfap2a    | True      |
| mScarlet3 | True      |

## Generated Plots

- `umap_by_sample.png`
- `umap_by_celltype.png` and `umap_split_sample_by_celltype.png` (when `celltype` is present)
- `feature_umaps_panel_f_markers.png`

Marker expression table: `marker_stats_by_celltype.csv`