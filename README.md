# Neurog2 Retina Similarity Analysis

This project compares Neurog2-9SA regenerated retinal neurons with wild-type retinal neurons using Scanpy-based single-cell RNA-seq analysis.

## Inputs

Expected local input files:

- `new_files/reclustered_refined_doubletsRemoved_threshold0.8_clustered_ddanalysed_doubletScores_0.5_neurog2.h5ad`
- `new_files/WT_annotated.h5ad`
- `GSM5600681_WT_raw_feature_bc_matrix.h5`

Large data files are intentionally ignored by git. Keep raw inputs in the project root or move/copy them into `data/raw/` for analysis.

## Environment

The dedicated project conda environment is stored locally under `.conda/`:

```bash
mamba env create -p .conda/envs/neurog2-retina -f environment.yml
mamba activate "$PWD/.conda/envs/neurog2-retina"
```

Or run a command without activating:

```bash
mamba run -p .conda/envs/neurog2-retina python scripts/check_candidate_against_figure.py
```

The first-pass pip requirements follow the versions used in the zebrafish retina similarity project:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Key versions:

- `scanpy==1.9.3`
- `anndata==0.8.0`
- `umap-learn==0.5.3`
- `python-igraph==0.10.4`
- `leidenalg==0.9.1`
- `doubletdetection==4.3.0.post1`

## Structure

- `configs/`: analysis parameters and file paths
- `data/raw/`: raw local data inputs, ignored by git
- `data/processed/`: processed AnnData outputs, ignored by git
- `notebooks/`: exploratory analysis notebooks
- `scripts/`: command-line analysis entry points
- `src/neurog2_similarity/`: reusable Python helpers
- `results/figures/`: generated plots, ignored by git
- `results/tables/`: generated tables, ignored by git
- `docs/`: notes for methods/rebuttal text

## Initial Analysis Goals

1. Replot existing Neurog2 and WT UMAPs to confirm input identity.
2. Audit AnnData metadata, preprocessing state, and available raw/count layers.
3. Reprocess WT and Neurog2 consistently where possible.
4. Compare generated Neurog2 clusters/timepoints with WT retinal neuron classes using integrated UMAPs and quantitative similarity scores.
