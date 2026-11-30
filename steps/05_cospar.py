#!/usr/bin/env python3
"""Step 5: CoSpar clonal fate coupling, pooled and per timepoint.

usage: python steps/05_cospar.py config.yaml

part 1 (this python): barcoded cells kept by `cell_filter` -> work/support/cospar_input.npz
part 2 (support.cospar_python, started automatically): CoSpar fate coupling from shared clones (source X_clone) for
each of support.cospar_times ('all' = timepoints pooled), at two levels:
  fates        the CARTA fates (carta.fates; progenitor cells are not a fate)  -> support/cospar_coupling_<time>.csv
  populations  the populations (config), progenitors included                 -> support/cospar_coupling_populations_<time>.csv
cospar_cells.csv: cells per time, level and state; cospar_coupling.pdf: all heatmaps
cospar_coupling_all.csv is the one used by steps 6 and 7.
"""
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings('ignore')
cfg_path = Path(sys.argv[1]).resolve()

if '--json' not in sys.argv:
    import pandas as pd
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from common import load, population_of, selected, umap_columns
    _, repo, cfg, run = load(cfg_path)
    cfg['_run'] = str(run)
    col, sp, cc = cfg['columns'], cfg['support'], cfg['carta']
    out = run / 'support'
    out.mkdir(parents=True, exist_ok=True)

    pop_of = population_of(cfg)
    cells = pd.read_parquet(repo / cfg['inputs']['cells'])
    pca = pd.read_parquet(repo / sp['pca'])
    assert pca.index.equals(cells.index), 'pca and cell table must have the same cells in the same order'
    ct = cells[col['celltype']].astype(str)
    keep = selected(cells, cfg, barcoded=True) & ct.isin(cc['fates']) & ct.isin(pop_of)
    fate = ct[keep].map(cc['fates'])
    clones = pd.Categorical(cells.loc[keep, col['clone']].astype(str))
    np.savez(out / 'cospar_input.npz',
             cell=cells.index[keep].values.astype(str),
             pca=pca.loc[keep].values.astype(np.float32),
             emb=np.asarray(cells.loc[keep, umap_columns(cfg)].values if set(umap_columns(cfg)) <= set(cells.columns)
                            else pca.loc[keep].values[:, :2], dtype=np.float32),
             clone=clones.codes, n_clones=len(clones.categories),
             time=np.asarray(cells.loc[keep, col['timepoint']].astype(str).map(cfg['timepoints']).astype(str), dtype=str),
             fate=np.asarray(np.where(fate == 'Undifferentiated', ct[keep].map(pop_of), fate), dtype=str),
             population=np.asarray(ct[keep].map(pop_of), dtype=str),
             fates=np.array([f for f in fate.value_counts().index if f != 'Undifferentiated'], dtype=str))
    js = out / 'config.json'
    json.dump(cfg, open(js, 'w'))
    print(f'{keep.sum():,} cells, {len(clones.categories):,} clones -> {out / "cospar_input.npz"}', flush=True)
    py = sp['cospar_python']
    os.execv(py, [py, '-u', os.path.abspath(__file__), str(cfg_path), '--json', str(js)])

import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.sparse import csr_matrix
import cospar as cs

cfg = json.load(open(sys.argv[sys.argv.index('--json') + 1]))
sp, cc = cfg['support'], cfg['carta']
out = Path(cfg['_run']) / 'support'
cs.settings.data_path = str(out / 'cospar_tmp')
cs.settings.figure_path = str(out / 'cospar_tmp')
cs.settings.verbosity = 0

d = np.load(out / 'cospar_input.npz', allow_pickle=False)
n = len(d['cell'])
x_clone = csr_matrix((np.ones(n), (np.arange(n), d['clone'])), shape=(n, int(d['n_clones'])))
day_of = {t: str(v) for t, v in cfg['timepoints'].items()}
levels = {'fates': (d['fate'], list(d['fates'])),
          'populations': (d['population'], [p for p in cfg['populations'] if p in set(d['population'])])}

res, counts = {}, []
for level, (state, order) in levels.items():
    adata = cs.pp.initialize_adata_object(
        X_state=d['pca'], cell_names=d['cell'], gene_names=np.array([f'pc{i + 1}' for i in range(d['pca'].shape[1])]),
        time_info=d['time'], X_clone=x_clone, X_pca=d['pca'], X_emb=d['emb'], state_info=state, data_des=cfg['run_name'])
    cs.hf.update_time_ordering(adata, updated_ordering=list(day_of.values()))
    for t in sp['cospar_times']:
        sel = list(day_of.values()) if t == 'all' else [day_of[t]]
        here = pd.Series(state[np.isin(d['time'], sel)]).value_counts()
        for s in order:
            counts.append({'time': t, 'level': level, 'state': s, 'cells': int(here.get(s, 0))})
        use = [s for s in order if here.get(s, 0) >= sp.get('cospar_min_cells', 1)]
        cs.tl.fate_coupling(adata, selected_fates=use, source='X_clone', selected_times=None if t == 'all' else sel)
        m = pd.DataFrame(adata.uns['fate_coupling_X_clone']['X_coupling'], index=use, columns=use).reindex(index=order, columns=order)
        m.to_csv(out / (f'cospar_coupling_{t}.csv' if level == 'fates' else f'cospar_coupling_populations_{t}.csv'))
        res[level, t] = m
        print(f'\n{level}, {t} ({len(use)} of {len(order)} states with cells):\n{m.round(3).to_string()}', flush=True)
pd.DataFrame(counts).to_csv(out / 'cospar_cells.csv', index=False)

short = cc.get('short', {})
times = list(sp['cospar_times'])
fig, axes = plt.subplots(2, len(times), figsize=(4.2 * len(times), 8.4))
for (level, t), m in res.items():
    ax = axes[list(levels).index(level), times.index(t)]
    lab = [short.get(f, f) for f in m.index]
    v = m.values.copy()
    np.fill_diagonal(v, np.nan)
    im = ax.imshow(v, cmap='magma_r', vmin=0)
    ax.set_xticks(range(len(lab)))
    ax.set_xticklabels(lab, rotation=90, fontsize=5)
    ax.set_yticks(range(len(lab)))
    ax.set_yticklabels(lab, fontsize=5)
    ax.set_title(f'CoSpar coupling, {level}, {t}', fontsize=8)
    fig.colorbar(im, ax=ax, shrink=0.6)
fig.tight_layout()
fig.savefig(out / 'cospar_coupling.pdf', metadata={'CreationDate': None})
