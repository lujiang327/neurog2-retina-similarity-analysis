# Candidate h5ad vs Neurog2 Figure Check

Input: `/Users/lujiang/Desktop/vs_projects/neurog2-retina-similarity-analysis/data/raw/annotated_clustered_ddanalysed_doubletScores_0.5_neurog2.h5ad`
Shape: **41,573 cells x 40,007 genes**

## Verdict
The file is biologically aligned with the figure annotations and marker set, but it is not an exact count match to either the initial manuscript UMAP stage or Sherine's final annotated plotting stage.

## Count Anchors: Manuscript Initial UMAP Stage

- Reference total: 48,919 cells
- Candidate total: 41,573 cells
- Delta: -7,346 cells

| sample             |   figure_count |   candidate_count |   delta |   candidate_vs_figure_pct |
|:-------------------|---------------:|------------------:|--------:|--------------------------:|
| control_2mo        |           9701 |              8960 |    -741 |                      92.4 |
| Neurog2_9SA_5weeks |          27732 |             21971 |   -5761 |                      79.2 |
| Neurog2_9SA_2mo    |          11486 |             10642 |    -844 |                      92.7 |

## Count Anchors: Sherine Final Annotated Plots Stage

These counts are from the local reference repo README section used with `plots.py` outputs such as `Reversed_stacked_bar_sample_by_celltype.png` and `dotplot_annotated_reclustered_refined_doubletsRemoved_threshold0.8_neurog2_markerGenes.png`.

- Reference total: 39,764 cells
- Candidate total: 41,573 cells
- Delta: +1,809 cells

| sample             |   reference_final_count |   candidate_count |   delta |   candidate_vs_reference_final_pct |
|:-------------------|------------------------:|------------------:|--------:|-----------------------------------:|
| control_2mo        |                    8818 |              8960 |     142 |                              101.6 |
| Neurog2_9SA_5weeks |                   20691 |             21971 |    1280 |                              106.2 |
| Neurog2_9SA_2mo    |                   10255 |             10642 |     387 |                              103.8 |

## Cell Types

| celltype   |   cells |
|:-----------|--------:|
| MG         |   22346 |
| MGPC       |     692 |
| BC         |   11211 |
| AC         |    4526 |
| Rod        |    2211 |
| Cones      |     587 |

## Sample x Cell Type Counts

| sample             |   MG |   MGPC |   BC |   AC |   Rod |   Cones |
|:-------------------|-----:|-------:|-----:|-----:|------:|--------:|
| control_2mo        | 8508 |      0 |  135 |    4 |   302 |      11 |
| Neurog2_9SA_2mo    | 6563 |    125 | 2715 |  458 |   715 |      66 |
| Neurog2_9SA_5weeks | 7275 |    567 | 8361 | 4064 |  1194 |     510 |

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
- `umap_by_celltype.png`
- `umap_split_sample_by_celltype.png`
- `feature_umaps_panel_f_markers.png`

Marker expression table: `marker_stats_by_celltype.csv`