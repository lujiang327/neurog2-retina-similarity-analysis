# Manuscript Candidate Selection

## Selected candidate

`annotated_reclustered_refined_doubletsRemoved_threshold0.8_neurog2.h5ad` in the project root

This is the best manuscript-match candidate when UMAP geometry, broad cell annotations, and cell-type ratios are prioritized over the manuscript's reported cell totals.

| Manuscript panel B reported total | Selected candidate | Interpretation |
|---|---:|---|
| mScarlet3 control | 8,818 | Later refined stage |
| Neurog2-9SA 5w | 20,691 | Later refined stage |
| Neurog2-9SA 2m | 10,255 | Later refined stage |
| Total | 39,764 | Later refined stage |

It contains a stored `X_umap`, the six manuscript cell types, and all figure marker genes
(`Rlbp1`, `Slc1a3`, `Ascl1`, `Cabp5`, `Isl1`, `Scgn`, `Gad2`, `Tfap2a`,
`Calb1`, `Chat`, `Rho`, `Arr3`, and `Gnat2`). Its UMAP geometry, specifically
matches the final `0.8` workflow branch in the repository. Its sample-by-celltype
fractions match panel D: control is predominantly MG, 5-week is enriched for BC
and AC, and 2-month is predominantly MG with substantial BC. It is also the
object used by the repository's final annotation and plotting scripts.

## What remains

The selected object already has the `celltype` column needed to reproduce panels
C--E: `MG`, `MGPC`, `BC`, `AC`, `Rod`, and `Cones`. Its lower total reflects the
later doublet-removal/refinement stage, which is likely the source of the
manuscript UMAP and downstream annotation panels.

## Other close candidates

`clustered_ddanalysed_doubletScores_0.8_neurog2.h5ad` has the reported cell
totals, but its stored UMAP includes populations not visibly represented in the
manuscript panel. The 41,573-cell
`annotated_clustered_ddanalysed_doubletScores_0.5_neurog2.h5ad` is biologically
annotated but cannot be the manuscript source because it is missing 7,346 cells.
