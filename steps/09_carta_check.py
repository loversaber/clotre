#!/usr/bin/env python3
"""Step 9: does the CARTA tree depend on the input filters? CARTA at carta.k with other filters than the main run.

usage: python steps/09_carta_check.py config.yaml            # run here (after step 1-3)
       python steps/09_carta_check.py config.yaml --submit   # as a SLURM CPU job (python run.py check)

the main run uses carta.min_cells_per_fate (a clone has a fate with at least this many cells of it) and carta.threshold
(fate profiles seen in fewer clones are dropped; CARTA's own default is no threshold). Each setting in carta.check
rebuilds the clone x fate matrix and runs larry.py (tree mode) at k = carta.k.

writes work/carta/check/:
  <tag>_clone_type_mat.csv, <tag>_{prog,assignment,labeling}.csv, <tag>.log   input and larry.py output per setting
  threshold_check.csv   per setting: profiles and clones entering CARTA, then every progenitor potency found in any
                        setting with the clones assigned to it (empty = not found)
a setting whose _prog.csv exists is skipped, so the step can be re-run after a timeout.
"""
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import load

cfg_path, repo, cfg, run = load(sys.argv[1])
tools, cc = cfg['tools'], cfg['carta']
carta = run / 'carta'
out = carta / 'check'
out.mkdir(parents=True, exist_ok=True)

if '--submit' in sys.argv:
    job = out / 'check.sbatch'
    job.write_text(f"""#!/bin/bash
#SBATCH -J {cfg['run_name']}_carta_check
#SBATCH -A {tools['slurm_cpu_account']}
#SBATCH -p {tools['slurm_cpu_partition']}
#SBATCH -N 1
#SBATCH -c 16
#SBATCH -t 36:00:00
#SBATCH -o {out}/check.%j.log
cd {repo}
{tools['python']} {Path(__file__).resolve()} {cfg_path}
rc=$?
echo "$(date '+%Y-%m-%d %H:%M') carta check job $SLURM_JOB_ID exit $rc" >> {run}/STATUS.txt
""")
    jid = subprocess.run(['sbatch', '--parsable', str(job)], capture_output=True, text=True, check=True).stdout.strip()
    with open(run / 'jobs.txt', 'a') as f:
        f.write(f'carta_check {jid}\n')
    print(f'submitted carta check {jid}; log {out}/check.{jid}.log')
    sys.exit()

counts = pd.read_csv(carta / 'clone_fate_counts.csv', index_col=0)
undiff = 'Undifferentiated'
fates = [c for c in counts.columns if c != undiff]
k = int(pd.read_csv(carta / 'pareto.csv').query('used').k.iloc[0])   # the k of the main tree (step 3)
env = dict(os.environ, GRB_LICENSE_FILE=tools['gurobi_license'])
larry = Path(tools['carta_dir']) / 'scripts' / 'larry.py'


def matrix(min_cells):
    pres = (counts[fates] >= min_cells).astype(int)
    pres.insert(0, undiff, (counts[undiff] > 0).astype(int))
    uniq, inv = np.unique(pres.values, axis=0, return_inverse=True)
    mat = pd.DataFrame(uniq, columns=pres.columns)
    mat['counts'] = np.bincount(inv.ravel(), minlength=len(uniq))
    return mat


def short(fs):
    return '+'.join(cc.get('short', {}).get(f, f) for f in fs)


settings = [{'min_cells': cc['min_cells_per_fate'], 'threshold': cc['threshold'], 'main': True}] + cc['check']
table = {}
for s in settings:
    tag = f"cells{s['min_cells']}_t{s['threshold']}"
    name = f"{tag} (main)" if s.get('main') else tag
    if s.get('main'):
        mat, prefix = pd.read_csv(carta / 'clone_type_mat.csv', index_col=0), carta / 'sweep' / f'k{k}'
    else:
        mat, prefix = matrix(s['min_cells']), out / tag
        mat.to_csv(out / f'{tag}_clone_type_mat.csv')
        if not Path(f'{prefix}_prog.csv').exists():
            t0 = time.time()
            cmd = [tools['carta_python'], str(larry), '-i', str(out / f'{tag}_clone_type_mat.csv'),
                   '-k', str(k), '-t', str(s['threshold']), '-r', '-o', str(prefix)]
            with open(f'{prefix}.log', 'w') as log:
                r = subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT)
            print(f'{tag}: {"ok" if r.returncode == 0 else "FAILED, see " + str(prefix) + ".log"} '
                  f'({time.time() - t0:.0f} s)', flush=True)
            if r.returncode != 0:
                continue
    inp = mat[(mat.counts >= s['threshold']) & (mat[fates].sum(axis=1) > 1)]
    prog = pd.read_csv(f'{prefix}_prog.csv', index_col=0)[fates]
    asg = pd.read_csv(f'{prefix}_assignment.csv', index_col=0).reindex(inp.index)
    col = {'fate profiles': len(inp), 'clones': int(inp.counts.sum())}
    for p in prog.index:
        members = asg.index[asg[str(p)] == 1] if str(p) in asg.columns else []
        col[short([f for f in fates if prog.loc[p, f]])] = int(inp.loc[members, 'counts'].sum())
    table[name] = col

tab = pd.DataFrame(table)
pots = sorted([i for i in tab.index if i not in ('fate profiles', 'clones')], key=lambda x: (-len(x.split('+')), x))
tab = tab.reindex(['fate profiles', 'clones'] + pots).astype('Int64')
tab.index.name = 'progenitor potency (clones assigned)'
tab.to_csv(out / 'threshold_check.csv')
pd.set_option('display.width', 250)
print(tab.to_string())
