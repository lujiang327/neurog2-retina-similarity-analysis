# Neurog2 analysis: figures for Thanh's revision review

Prepared November 10, 2026 from the saved analysis, figures, and generating scripts. This guide selects existing results; it does not report a new analysis.

## Suggested meeting order

| Order | Figure | Question for discussion |
| --- | --- | --- |
| 1 | Final Neurog2 UMAP with cell types and Leiden IDs | Which annotated populations or clusters should the revision focus on? |
| 2 | WT-only HVG centroid similarity | Do the annotated populations resemble their expected WT broad types? |
| 3 | Broad shared-expression centroid similarity | Is the finding robust to a much broader feature panel? |
| 4 | Per-cell fidelity by timepoint | Which populations are heterogeneous, and is the 2-month pattern worth pursuing? |
| 5 | Corrected WT annotation | Is the reference annotation appropriate, especially Leiden 61? |
| 6 | WT AC/BC marker check | Does the marker evidence still support the reference correction? |

## 1. Final Neurog2 annotations and clusters

![Final Neurog2 cell types and Leiden clusters](manuscript_source_notebook/umap_celltype_and_leiden.png)

[Open original figure](manuscript_source_notebook/umap_celltype_and_leiden.png).

This is the final manuscript-matched embedding, with broad labels and Leiden IDs. The source is `annotated_reclustered_refined_doubletsRemoved_threshold0.8_neurog2.h5ad`. Geometry and annotation were the basis for selecting it; historical manuscript cell counts were not treated as the acceptance criterion.

Decision: choose specific AC/BC clusters for closer marker or subtype review. UMAP shape alone does not establish transcriptional fidelity. This overview includes the full final object; the fidelity comparisons below include only the two Neurog2 treatment timepoints, exact count matches, and five broad types. MGPC is not scored because this analysis did not define a matched WT MGPC reference.

## 2. Primary exploratory result: WT-only HVG centroid similarity

![WT-only HVG centroid Pearson and cosine](mouse_fidelity_harmonized/pooled_neurog2_wt_hvg_centroid_similarity_heatmap.png)

[Open original figure](mouse_fidelity_harmonized/pooled_neurog2_wt_hvg_centroid_similarity_heatmap.png) | [Exact 2,000-gene list](mouse_fidelity_harmonized/wt_seurat_hvg_genes.csv) | [Pearson values](mouse_fidelity_harmonized/pooled_neurog2_wt_hvg_centroid_pearson.csv)

Features: 2,000 Seurat-flavor HVGs selected from WT expression alone, after restricting to shared genes detected in at least 5% of WT cells and excluding `mt-`, `Rpl`, and `Rps` prefixes. Feature selection does not use Neurog2 labels; centroid grouping does use the existing labels. WT HVGs were selected using the full WT dataset, so this is not an independently held-out validation.

Each row pools the 5-week and 2-month Neurog2 cells of that broad type. The matching WT type is the highest-scoring column in every row for both metrics.

| Matching broad type | Pearson | Cosine |
| --- | ---: | ---: |
| AC | 0.578 | 0.713 |
| BC | 0.656 | 0.756 |
| Cones | 0.854 | 0.895 |
| MG | 0.859 | 0.891 |
| Rod | 0.869 | 0.901 |

Interpretation: the group-average expression patterns support the broad annotations. AC and BC have lower agreement than the other types in this analysis. Correlations are not percentages of fidelity, and pooled centroids can conceal heterogeneous cells or subtypes.

Decision: use this as the starting candidate for a revision panel, then add per-cell and replicate-aware validation before making a stronger fidelity claim.

## 3. Robustness: broad shared-expression panel

![Broad shared-expression centroid similarity](mouse_fidelity_harmonized/pooled_neurog2_broad_shared_centroid_similarity_heatmap.png)

[Open original figure](mouse_fidelity_harmonized/pooled_neurog2_broad_shared_centroid_similarity_heatmap.png) | [Exact 8,647-gene list](mouse_fidelity_harmonized/broad_shared_expressed_genes.csv)

The same preprocessing and cell groups are compared using all 8,647 genes passing the WT detection and technical-gene filters. Matching-type Pearson values are AC 0.735, BC 0.782, cones 0.886, MG 0.849, and rod 0.871. Every row again matches its expected WT type most strongly in both metrics.

The broad panel has higher cross-type similarity, consistent with shared expression programs contributing to the scores. A higher number than the HVG result is not proof of better biology: the feature space changed.

Decision: retain as a robustness/supplementary panel rather than selecting the panel simply because it gives the largest scores.

## 4. Timepoint and cell-to-cell variation

![Harmonized per-cell fidelity by timepoint](mouse_fidelity_harmonized/per_cell_fidelity_by_sample.png)

[Open original figure](mouse_fidelity_harmonized/per_cell_fidelity_by_sample.png) | [Summary and cell counts](mouse_fidelity_harmonized/per_cell_fidelity_summary.csv)

These distributions use a different feature design: each broad type's WT-derived 500-gene panel, with a 70% WT reference and 30% held-out WT comparison. They are not the per-cell counterpart of the common-HVG heatmap. Only `Neurog2_9SA_5weeks` and `Neurog2_9SA_2mo` are included; mScarlet3 control is excluded.

| Broad type | WT held-out median Pearson | 5-week median Pearson | 2-month median Pearson | 5-week / 2-month cells |
| --- | ---: | ---: | ---: | ---: |
| AC | 0.498 | 0.236 | 0.298 | 3,727 / 444 |
| BC | 0.563 | 0.493 | 0.511 | 7,614 / 2,588 |
| Cones | 0.736 | 0.655 | 0.717 | 474 / 59 |
| MG | 0.759 | 0.547 | 0.595 | 6,043 / 6,422 |
| Rod | 0.715 | 0.554 | 0.606 | 1,115 / 485 |

AC shows the weakest matching-type per-cell scores in this targeted analysis. All five types have higher median scores at 2 months, but these are descriptive comparisons. The 2-month cone group has only 59 cells. Cells are not independent biological replicates, and available replicate metadata must be checked before significance testing. Pooling in the heatmaps is cell-weighted; it does not give equal weight to timepoints or biological samples.

Decision: prioritize an AC cluster/subtype analysis and a common-HVG per-cell/timepoint analysis. Treat maturation as a hypothesis, since batch effects, subtype composition, and depth could also contribute.

## 5. WT reference after annotation correction

![Corrected WT cell-type UMAP](wt_cluster61_annotation_check/WT_corrected_celltype_umap.png)

[Open original figure](wt_cluster61_annotation_check/WT_corrected_celltype_umap.png).

The reference used for fidelity was `WT_annotated_leiden61_AC_corrected.h5ad`. Following the review of the circled population, 65 Leiden-61 cells were relabeled from BC to AC. The original WT file was retained.

Decision: confirm acceptance of this reference correction before extending subtype-level comparisons.

## 6. Marker evidence for the WT correction

![WT AC and BC marker check](wt_cluster61_annotation_check/cluster61_ac_bc_marker_umaps.png)

[Open original figure](wt_cluster61_annotation_check/cluster61_ac_bc_marker_umaps.png) | [Original diagnostic report](wt_cluster61_annotation_check/report.md) | [Marker statistics](wt_cluster61_annotation_check/cluster61_marker_summary.csv)

The diagnostic supported AC identity through the Pax6/Slc6a1 program and weak core BC markers such as Vsx2, Cabp5, Grm6, and Trpm1. This is annotation support, not an independent measure of regeneration fidelity. If challenged in revision, reproduce the marker comparison on an explicitly documented expression representation and assess its sensitivity to the small correction.

## Recommended revision priorities

1. Compute per-cell similarity on the same 2,000 WT-HVG panel used in the primary heatmap, with WT reference/validation splitting performed before HVG selection. Add WT-to-WT and wrong-type comparisons.
2. Split the centroid heatmaps by 5 weeks and 2 months. Inspect biological replicate/donor metadata, then use sample-level summaries or pseudobulk where supported. If replicate information cannot be recovered, keep timepoint comparisons descriptive.
3. Investigate AC first: plot scores by Leiden cluster, examine WT subtype composition, and compare canonical AC markers, residual MG programs, and immature/stress programs. Check QC/depth alongside score differences.
4. For the cell types Thanh prioritizes, show WT-versus-Neurog2 marker dotplots and interpretable gene-level differences using the documented expression scale. Count-model DE is constrained by the absence of recovered WT UMI counts.
5. Assemble a final revision figure only after these checks: annotation overview, common-HVG similarity, per-cell/timepoint distributions, and selected marker evidence. Export vector or high-resolution panels with complete legends and cell/replicate counts.

## Processing history and limits to preserve in the revision

- The final Neurog2 object contained transformed/scaled expression unsuitable for direct count-scale comparison. Expression was recovered from the earlier `neurog2.h5ad` through exact sample-plus-cell-ID matches: 39,594 of 39,764 final cells. The 170 unmatched cells were excluded from count-based comparisons.
- WT `raw.X` behaved as library-normalized expression at approximately 10,000 per cell; its name does not imply raw UMI counts. Neurog2 predecessor `raw.X` contained integer counts. Both were brought to CP10K plus `log1p` before the retained comparisons.
- Harmonized normalization controls expression scale; it is not batch correction. Cross-study effects remain possible.
- Similarity supports transcriptional resemblance of annotated groups. It does not by itself establish lineage origin, regeneration, function, or complete maturity.
- A clean diagonal is not a criterion for choosing a method. Report fixed feature-selection rules and retain discordant observations.

## Figures to keep as secondary or historical

- [500-gene identity-signature enrichment](mouse_fidelity_harmonized/pooled_neurog2_identity_signature_heatmap.png): a custom mean WT-centroid-standardized signature score, not Pearson, cosine, GSEA, or a formal fidelity probability.
- [Target-specific 500-gene Pearson/cosine](mouse_fidelity_harmonized/pooled_neurog2_identity_signature_similarity_heatmap.png): useful targeted support, but columns use different gene panels, limiting cross-column interpretation.
- [Union-of-signatures centroid heatmap](mouse_fidelity_harmonized/pooled_neurog2_vs_wt_centroid_heatmap.png): a 2,394-gene marker-union comparison; retain for sensitivity rather than preferring only the cleaner-looking matrix.
- `results/mouse_fidelity/`: superseded results from incompatible expression representations. Do not use these early figures to support biological conclusions; use `results/mouse_fidelity_harmonized/`.

The `neurog2_web_visualization.h5ad` delivery file provides final matched-cell annotations and UMAP, CP10K-plus-log1p expression in `X`, and recovered counts in `layers['counts']` for follow-up exploration.
