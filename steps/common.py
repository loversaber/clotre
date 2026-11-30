"""Shared by the steps: config, work folder, cell selection.

All paths in the config are relative to the folder of the config file; outputs go to `results_dir` (default work/)
in that folder.
"""
from pathlib import Path

import pandas as pd
import yaml

missing_clone = ['nan', 'None', '']


def merge(base, over):
    out = dict(base)
    for k, v in over.items():
        out[k] = merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


def read_config(path):
    """a config may start with `base: <other config>` (relative to it): its sections then override those of the base
    (dictionaries merged, lists and values replaced), e.g. a private copy that only sets the `tools` paths"""
    path = Path(path).resolve()
    cfg = yaml.safe_load(open(path))
    if 'base' in cfg:
        cfg = merge(read_config(path.parent / cfg.pop('base')), cfg)
    return cfg


def load(path):
    """config path, folder of the config, config, work folder"""
    path = Path(path).resolve()
    cfg = read_config(path)
    return path, path.parent, cfg, path.parent / cfg.get('results_dir', 'work')


def save_config(cfg, path):
    with open(path, 'w') as f:
        yaml.safe_dump(cfg, f, sort_keys=False, allow_unicode=True)


def read_table(path):
    path = Path(path)
    return pd.read_pickle(path) if path.suffix == '.pkl' else pd.read_csv(path, index_col=0)


def umap_columns(cfg):
    return list(cfg['columns'].get('umap', ['UMAP1', 'UMAP2']))


def population_of(cfg):
    return {ct: p for p, cts in cfg['populations'].items() for ct in cts}


def selected(cells, cfg, barcoded=False, timepoints=True):
    """boolean mask: cells passing cell_filter, optionally with a clone and at a configured timepoint"""
    col = cfg['columns']
    keep = cells[col['celltype']].notna()
    for c, v in cfg.get('cell_filter', {}).items():
        keep &= cells[c].astype(str) == v
    if barcoded:
        keep &= ~cells[col['clone']].astype(str).isin(missing_clone)
    if timepoints:
        keep &= cells[col['timepoint']].astype(str).isin(cfg['timepoints'])
    return keep
