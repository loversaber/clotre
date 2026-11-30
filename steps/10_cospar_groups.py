#!/usr/bin/env python3
"""Step 10: CoSpar fate coupling per group of cells (e.g. tissue or donor), timepoints pooled and per timepoint. Not used
for the tree.

usage: python steps/10_cospar_groups.py config.yaml            # run here
       python steps/10_cospar_groups.py config.yaml --submit   # as a SLURM CPU job (python run.py groups)

same cells, levels (fates, populations) and settings as step 5, split into the groups of support.cospar_groups:
  column   column of the cell table
  pattern  optional regular expression; the group is its first bracketed part (e.g. '\+(.+)$': the text after '+')
  values   the groups to run
part 1 (this python): input -> work/cospar_groups/cospar_input.npz
part 2 (support.cospar_python, started automatically): coupling for each group and each time in support.cospar_times
writes work/cospar_groups/: coupling_<group>_<time>.csv (fates), coupling_populations_<group>_<time>.csv,
  cells.csv (cells per group, time, level and state)
"""
import json
import os
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings('ignore')
cfg_path = Path(sys.argv[1]).resolve()

if '--json' not in sys.argv:
    import pandas as pd
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from common import load, population_of, selected
    _, repo, cfg, run = load(cfg_path)
    col, sp, cc, tools = cfg['columns'], cfg['support'], cfg['carta'], cfg['tools']
    out = run / 'cospar_groups'
    out.mkdir(parents=True, exist_ok=True)

    if '--submit' in sys.argv:
        job = out / 'groups.sbatch'
        job.write_text(f"""#!/bin/bash
#SBATCH -J {cfg['run_name']}_cospar_groups
#SBATCH -A {tools['slurm_cpu_account']}
#SBATCH -p {tools['slurm_cpu_partition']}
#SBATCH -N 1
#SBATCH -c 16
#SBATCH -t 04:00:00
#SBATCH -o {out}/groups.%j.log
cd {repo}
{tools['python']} {Path(__file__).resolve()} {cfg_path}
rc=$?
echo "$(date '+%Y-%m-%d %H:%M') cospar groups job $SLURM_JOB_ID exit $rc" >> {run}/STATUS.txt
""")
        jid = subprocess.run(['sbatch', '--parsable', str(job)], capture_output=True, text=True, check=True).stdout.strip()
        with open(run / 'jobs.txt', 'a') as f:
            f.write(f'cospar_groups {jid}\n')
        print(f'submitted cospar groups {jid}; log {out}/groups.{jid}.log')
        sys.exit()

    pop_of = population_of(cfg)
    cells = pd.read_parquet(repo / cfg['inputs']['cells'])
    pca = pd.read_parquet(repo / sp['pca'])
    assert pca.index.equals(cells.index), 'pca and cell table must have the same cells in the same order'
    ct = cells[col['celltype']].astype(str)
    keep = selected(cells, cfg, barcoded=True) & ct.isin(cc['fates']) & ct.isin(pop_of)
    fate = ct[keep].map(cc['fates'])
    gr = sp['cospar_groups']
    group = cells[gr['column']].astype(str)
    if gr.get('pattern'):
        group = group.str.extract(gr['pattern'], expand=False)
    clones = pd.Categorical(cells.loc[keep, col['clone']].astype(str))
    np.savez(out / 'cospar_input.npz',
             cell=cells.index[keep].values.astype(str),
             pca=pca.loc[keep].values.astype(np.float32),
             clone=clones.codes, n_clones=len(clones.categories),
             time=np.asarray(cells.loc[keep, col['timepoint']].astype(str).map(cfg['timepoints']).astype(str), dtype=str),
             group=np.asarray(group[keep], dtype=str),
             fate=np.asarray(np.where(fate == 'Undifferentiated', ct[keep].map(pop_of), fate), dtype=str),
             population=np.asarray(ct[keep].map(pop_of), dtype=str),
             fates=np.array([f for f in fate.value_counts().index if f != 'Undifferentiated'], dtype=str))
    cfg['_run'] = str(run)
    js = out / 'config.json'
    json.dump(cfg, open(js, 'w'))
    print(f'{keep.sum():,} cells, {len(clones.categories):,} clones -> {out / "cospar_input.npz"}', flush=True)
    py = sp['cospar_python']
    os.execv(py, [py, '-u', os.path.abspath(__file__), str(cfg_path), '--json', str(js)])

import pandas as pd
from scipy.sparse import csr_matrix
import cospar as cs

cfg = json.load(open(sys.argv[sys.argv.index('--json') + 1]))
sp, cc = cfg['support'], cfg['carta']
out = Path(cfg['_run']) / 'cospar_groups'
cs.settings.data_path = str(out / 'cospar_tmp')
cs.settings.figure_path = str(out / 'cospar_tmp')
cs.settings.verbosity = 0

d = np.load(out / 'cospar_input.npz', allow_pickle=False)
day_of = {t: str(v) for t, v in cfg['timepoints'].items()}
levels = {'fates': (d['fate'], list(d['fates'])),
          'populations': (d['population'], [p for p in cfg['populations'] if p in set(d['population'])])}
groups, times = list(map(str, sp['cospar_groups']['values'])), list(sp['cospar_times'])

counts = []
for tis in groups:
    idx = np.where(d['group'] == tis)[0]
    codes = pd.Categorical(d['clone'][idx]).codes
    x_clone = csr_matrix((np.ones(len(idx)), (np.arange(len(idx)), codes)), shape=(len(idx), codes.max() + 1))
    tis_times = [t for t in day_of.values() if t in set(d['time'][idx])]
    for level, (state_all, order) in levels.items():
        state = state_all[idx]
        adata = cs.pp.initialize_adata_object(
            X_state=d['pca'][idx], cell_names=d['cell'][idx],
            gene_names=np.array([f'pc{i + 1}' for i in range(d['pca'].shape[1])]), time_info=d['time'][idx],
            X_clone=x_clone, X_pca=d['pca'][idx], X_emb=d['pca'][idx, :2], state_info=state, data_des=f"{cfg['run_name']}_{tis}")
        cs.hf.update_time_ordering(adata, updated_ordering=tis_times)
        for t in times:
            sel = list(day_of.values()) if t == 'all' else [day_of[t]]
            here = pd.Series(state[np.isin(d['time'][idx], sel)]).value_counts()
            for s in order:
                counts.append({'group': tis, 'time': t, 'level': level, 'state': s, 'cells': int(here.get(s, 0))})
            use = [s for s in order if here.get(s, 0) >= sp.get('cospar_min_cells', 1)]
            cs.tl.fate_coupling(adata, selected_fates=use, source='X_clone', selected_times=None if t == 'all' else sel)
            m = pd.DataFrame(adata.uns['fate_coupling_X_clone']['X_coupling'], index=use, columns=use).reindex(index=order, columns=order)
            m.to_csv(out / (f'coupling_{tis}_{t}.csv' if level == 'fates' else f'coupling_populations_{tis}_{t}.csv'))
            print(f'\n{tis}, {level}, {t} ({len(use)} of {len(order)} states with cells, {len(idx):,} cells):\n'
                  f'{m.round(3).to_string()}', flush=True)
pd.DataFrame(counts).to_csv(out / 'cells.csv', index=False)

