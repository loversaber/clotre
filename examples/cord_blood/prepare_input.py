"""Make the clotre example inputs from the CLADES cord blood data (figshare 10.6084/m9.figshare.27908142,
CordBlood_Refine) and the CLADES code (github.com/StatBiomed/clonaltrans, release v1.2.0).

    python prepare_input.py <folder with adata_cord_blood_as_submitted.h5ad> <clonaltrans folder (v1.2.0)>

writes inputs/ next to this script:
  cells.parquet     one row per cell: clone (empty if no barcode), cell type (def_lab), timepoint, experiment, GFP,
                    UMAP1, UMAP2
  pca.parquet       X_pca of the same cells (50 components), for PAGA and CoSpar
  clades_graph.csv  the CLADES v1.2.0 transition graph (demo/Human_CordBlood/paga_transitions.csv, MIT licence), as
                    the previous graph the candidate edges start from
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

src, clonaltrans = Path(sys.argv[1]), Path(sys.argv[2])
out = Path(__file__).parent / 'inputs'
out.mkdir(exist_ok=True)

a = ad.read_h5ad(src / 'adata_cord_blood_as_submitted.h5ad', backed='r')
obs = a.obs
clone = obs.clones.astype(str).where(obs.clones.astype(str) != 'Clone_')
cells = pd.DataFrame({'clone': clone, 'celltype': obs.def_lab.astype(str), 'timepoint': obs.Timepoint.astype(str),
                      'experiment': obs.Tissue.astype(str), 'GFP': obs.GFP.astype(str),
                      'UMAP1': a.obsm['X_umap'][:, 0], 'UMAP2': a.obsm['X_umap'][:, 1]}, index=obs.index)
cells.to_parquet(out / 'cells.parquet')
pd.DataFrame(np.asarray(a.obsm['X_pca'], dtype=np.float32), index=obs.index,
             columns=[f'pc{i + 1}' for i in range(a.obsm['X_pca'].shape[1])]).to_parquet(out / 'pca.parquet')

g = pd.read_csv(clonaltrans / 'demo' / 'Human_CordBlood' / 'paga_transitions.csv', index_col=0)
g.to_csv(out / 'clades_graph.csv')
print(f'{len(cells):,} cells ({cells.clone.notna().sum():,} barcoded); graph {int(g.values.sum())} edges')
