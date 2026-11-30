#!/usr/bin/env python3
"""clotre: differentiation tree of a clonal (lineage tracing) single-cell dataset from CARTA, PAGA and CoSpar.

usage: python run.py tree <config>      # steps 1-8: CARTA, PAGA, CoSpar, candidate edges, fate trees, consensus tree
                                        # and transition graph (one SLURM CPU job; --here: in this shell)
       python run.py check <config>     # optional, after tree: CARTA with other input filters (SLURM CPU job, step 9)
       python run.py groups <config>    # optional: CoSpar fate coupling per group of cells, e.g. tissue (SLURM CPU
                                        # job, step 10; --here: in this shell)
       python run.py export <config>    # copy the main results from work/ to results/tree/
       python run.py status <config>    # jobs, work/STATUS.txt and which outputs exist

All paths in the config are relative to the config's folder; outputs go to work/ there (results_dir).
`python` must be the environment in tools.python.
"""
import shutil
import subprocess
import sys
from pathlib import Path

steps = Path(__file__).resolve().parent / 'steps'
sys.path.insert(0, str(steps))
from common import load

parts = ('tree', 'check', 'groups', 'export', 'status')
args = [a for a in sys.argv[1:] if not a.startswith('--')]
if len(args) != 2 or args[0] not in parts:
    sys.exit(__doc__)
part = args[0]
cfg_path, base, cfg, run = load(args[1])
run.mkdir(parents=True, exist_ok=True)
tools, py = cfg['tools'], cfg['tools']['python']
tree_steps = sorted(str(p) for p in steps.glob('0[1-8]_*.py'))


def sh(*a):
    return subprocess.run(list(a), capture_output=True, text=True, check=True).stdout.strip()


if part == 'tree':
    if '--here' in sys.argv:
        for s in tree_steps:
            print('>>', Path(s).stem, flush=True)
            subprocess.run([py, s, str(cfg_path)], check=True)
        sys.exit()
    job = run / 'tree.sbatch'
    job.write_text(f"""#!/bin/bash
#SBATCH -A {tools['slurm_cpu_account']}
#SBATCH -p {tools['slurm_cpu_partition']}
#SBATCH -N 1
#SBATCH -c 16
#SBATCH -J {cfg['run_name']}_tree
#SBATCH -t 12:00:00
#SBATCH -o {run}/tree.%j.log
set -e
cd {base}
""" + '\n'.join(f'echo ">> {Path(s).stem}"; {py} {s} {cfg_path}' for s in tree_steps) + f"""
echo "$(date '+%Y-%m-%d %H:%M') tree job $SLURM_JOB_ID: steps 1-8 done" >> {run}/STATUS.txt
""")
    jid = sh('sbatch', '--parsable', str(job))
    with open(run / 'jobs.txt', 'a') as f:
        f.write(f'tree {jid}\n')
    print(f'submitted tree job {jid}; log {run}/tree.{jid}.log')

elif part == 'check':
    assert (run / 'carta' / 'pareto.csv').exists(), 'run tree first'
    subprocess.run([py, str(steps / '09_carta_check.py'), str(cfg_path), '--submit'], check=True)

elif part == 'groups':
    subprocess.run([py, str(steps / '10_cospar_groups.py'), str(cfg_path)] + ([] if '--here' in sys.argv else ['--submit']),
                   check=True)

elif part == 'export':
    import pandas as pd
    k = int(pd.read_csv(run / 'carta' / 'pareto.csv').query('used').k.iloc[0])
    files = {
        'carta/choice_of_k.pdf': 'carta/pareto.pdf',
        'carta/tree.pdf': f'carta/tree_k{k}.pdf',
        'carta/progenitors.csv': f'carta/tree_k{k}_progenitors.csv',
        'carta/threshold_check.csv': 'carta/check/threshold_check.csv',
        'paga/connectivity.csv': 'support/paga_connectivity.csv',
        'paga/connectivity.pdf': 'support/paga_connectivity.pdf',
        'paga/paga_umap.pdf': 'support/paga_umap.pdf',
        'consensus/fate_trees_carta_cospar_paga.pdf': 'support/trees.pdf',
        'consensus/consensus_tree.pdf': 'support/consensus_tree.pdf',
        'consensus/transition_graph.pdf': 'support/transition_tree.pdf',
        'consensus/transition_graph.csv': 'support/transition_graph.csv',
        'consensus/candidate_edges.csv': 'support/edges.csv',
    }
    for t in cfg['support']['cospar_times']:
        files[f'cospar/coupling_fates_{t}.csv'] = f'support/cospar_coupling_{t}.csv'
        files[f'cospar/coupling_populations_{t}.csv'] = f'support/cospar_coupling_populations_{t}.csv'
    for f in sorted((run / 'cospar_groups').glob('*.csv')):
        files[f'cospar/by_group/{f.name}'] = f'cospar_groups/{f.name}'
    out = base / cfg.get('export_dir', 'results') / 'tree'
    n = 0
    for dst, src in files.items():
        if (run / src).exists():
            (out / dst).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(run / src, out / dst)
            n += 1
    print(f'{n} files -> {out}')

else:
    jobs = {}
    for f in [run / 'jobs.txt']:
        if f.exists():
            jobs.update(dict(line.split()[:2] for line in f.read_text().splitlines() if line.strip()))
    if jobs:
        print(sh('sacct', '-X', '-j', ','.join(jobs.values()), '-o', 'JobID,JobName%22,State,Elapsed,End'))
    if (run / 'STATUS.txt').exists():
        print('\n' + (run / 'STATUS.txt').read_text())
    expect = {'carta': ['tree_k*.pdf', 'pareto.pdf'],
              'support': ['edges.csv', 'trees.pdf', 'paga_umap.pdf', 'cospar_coupling_all.csv', 'transition_graph.csv']}
    for d, pats in expect.items():
        print(f'{d + "/":10s}' + '  '.join(f'{p} {"ok" if list((run / d).glob(p)) else "-"}' for p in pats))
