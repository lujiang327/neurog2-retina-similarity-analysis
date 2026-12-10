# Neurog2 web-visualization H5AD

File: `neurog2_web_visualization.h5ad`

This file contains the final manuscript-matched Neurog2 cell annotations and UMAP coordinates, paired with recovered count-level expression from the predecessor Neurog2 object.

## Use of expression values

- `X`: per-cell library-size normalized to 10,000, then `log1p` transformed. Use this directly for gene UMAPs, dot plots, violin plots, and ordinary marker-expression views. Do not normalize or log-transform `X` again.
- `layers["counts"]`: recovered UMI counts. Use this layer for count-aware differential-expression workflows when supported by the visualization or analysis tool.
- `obsm["X_umap"]`: supplied manuscript-matched UMAP coordinates. Do not recompute UMAP unless a separate analysis is intended.

## Metadata

- `obs["celltype"]`: final broad retinal cell-type annotation.
- `obs["leiden"]`: final Leiden cluster annotation.
- `obs["sample"]`: sample identity.

The package contains 39,594 cells with exact matches between the final annotation object and recovered count source. The 170 final cells without an exact sample-plus-cell-ID count match were excluded.
