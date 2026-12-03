#!/usr/bin/env python3
"""Step 8: consensus differentiation tree of CARTA, CoSpar and PAGA, and the transition graph derived from it.

usage: python steps/08_consensus.py config.yaml

1. consensus fate tree
   each method's fate similarity (step 7) is turned into ranks (0-1 over the fate pairs, so the three scales are
   comparable); the consensus similarity is their mean; tree: average linkage on 1 - consensus.
   support of a branch = number of the three method trees (average linkage, step 7) with the same group of fates.
   check without PAGA: the same consensus from CARTA and CoSpar only (the two clonal methods); column without_paga
   of consensus_clades.csv = 1 if the branch is also in that tree.
2. transition graph between populations, from the candidate edges (step 6) and the consensus tree
   fates of a population: for a population with clonal data (>= edges.min_d3_clones of its first-timepoint clones
   seen later), the fates reached by >= edges.clonal_support of those clones (potency.csv); otherwise its own fate
   (progenitors without a fate and without clonal data: all fates).
   level of a population: the smallest branch of the consensus tree holding all its fates.
   an edge A -> B is tree-consistent when B's level lies within A's level (differentiation narrows the fates) and,
   when A has clonal data and B has a fate of its own, A's clones reach that fate.
   kept:  agree, clonal only                       (clonal evidence; flagged when not tree-consistent)
          paga only, no clonal data                when tree-consistent, except a paga only edge whose low clonal
                                                   share is informative (>= edges.informative_clones of A's clones
                                                   followed and >= edges.informative_target_cells cells of B after the
                                                   first timepoint): the clones could have shown it, so it is left out
   left out: no support, mature-mature, and paga only / no clonal data edges that are not tree-consistent
   every population must be reachable from the first one (checked).
writes work/support/: consensus_similarity.csv, consensus_similarity_without_paga.csv, consensus_clades.csv,
  population_levels.csv,
  transition_edges.csv (every candidate with the decision and the reason), transition_graph.csv (source x target,
  1 = edge; the CLADES graph table format), consensus_tree.pdf (consensus tree + transition graph on the PAGA layout),
  transition_tree.pdf (the transition graph as a hierarchy tree)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import dendrogram, linkage, to_tree
from scipy.sparse.csgraph import shortest_path
from scipy.spatial.distance import squareform
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import load
import hierarchy_plot

cfg_path, repo, cfg, run = load(sys.argv[1])
cc, ec = cfg['carta'], cfg['edges']
out = run / 'support'
short = cc.get('short', {})
pops = list(cfg['populations'])
terminal = set(cfg['terminal'])
tps = list(cfg['timepoints'])

methods = {m: pd.read_csv(out / f'fate_similarity_{m}.csv', index_col=0) for m in ['carta', 'cospar', 'paga']}
fates = list(methods['carta'].index)
n = len(fates)
iu = np.triu_indices(n, 1)


def tree_of(sim):
    d = 1 - sim
    np.fill_diagonal(d, 0)
    return linkage(squareform((d + d.T) / 2, checks=False), method='average')


def clades(z):
    """groups of fates (frozensets) of the internal branches of a linkage"""
    res = []

    def walk(node):
        if node.is_leaf():
            return frozenset([fates[node.id]])
        s = walk(node.left) | walk(node.right)
        res.append(s)
        return s
    walk(to_tree(z))
    return res


ranked = {}
for m, s in methods.items():
    r = np.eye(n)
    r[iu] = (rankdata(s.values[iu]) - 1) / (len(iu[0]) - 1)
    ranked[m] = r + np.triu(r, 1).T
cons = pd.DataFrame(np.mean(list(ranked.values()), axis=0), index=fates, columns=fates)
np.fill_diagonal(cons.values, 1)
cons.round(3).to_csv(out / 'consensus_similarity.csv')
cons_np = pd.DataFrame(np.mean([ranked['carta'], ranked['cospar']], axis=0), index=fates, columns=fates)
np.fill_diagonal(cons_np.values, 1)
cons_np.round(3).to_csv(out / 'consensus_similarity_without_paga.csv')

z = tree_of(cons.values.copy())
method_clades = {m: set(clades(tree_of(s.values.copy()))) for m, s in methods.items()}
cl = sorted(clades(z), key=len)
cl_tab = pd.DataFrame([{'fates': '+'.join(short.get(f, f) for f in fates if f in c), 'n_fates': len(c),
                        **{m: int(c in method_clades[m]) for m in methods},
                        'support': sum(c in method_clades[m] for m in methods)} for c in cl])
clades_np = set(clades(tree_of(cons_np.values.copy())))
cl_tab['without_paga'] = [int(c in clades_np) for c in cl]
same_np = clades_np == set(cl)
cl_tab.to_csv(out / 'consensus_clades.csv', index=False)

# population levels
pot = pd.read_csv(out / 'potency.csv', index_col=0)
fate_of_pop = {p: {cc['fates'][ct] for ct in cts} - {'Undifferentiated'} for p, cts in cfg['populations'].items()}
levels, has_clones = [], {}
for p in pops:
    has_clones[p] = p in pot.index and pot.loc[p, 'seen_later'] >= ec['min_d3_clones']
    if has_clones[p]:
        fs, source = {f for f in fates if pot.loc[p, f] >= ec['clonal_support']} | fate_of_pop[p], 'clones'
    elif fate_of_pop[p]:
        fs, source = fate_of_pop[p], 'own fate'
    else:
        fs, source = set(fates), 'no clonal data: all fates'
    level = next(c for c in cl + [frozenset(fates)] if fs <= c)
    levels.append({'population': p, 'fates_from': source, 'fates': '+'.join(short.get(f, f) for f in fates if f in fs),
                   'level': '+'.join(short.get(f, f) for f in fates if f in level), '_level': level})
levels = pd.DataFrame(levels).set_index('population')
fates_of = {p: {f for f in fates if short.get(f, f) in levels.loc[p, 'fates'].split('+')} for p in pops}
levels.drop(columns='_level').to_csv(out / 'population_levels.csv')
lev = levels['_level']

# transition graph
edges = pd.read_csv(out / 'edges.csv')
dec = []
for e in edges.itertuples():
    reached = not (has_clones[e.source] and fate_of_pop[e.target]) or fate_of_pop[e.target] <= fates_of[e.source]
    consistent = lev[e.target] <= lev[e.source] and reached
    if e.status in ('agree', 'clonal only'):
        keep, why = True, 'clonal evidence' + ('' if consistent else '; NOT tree-consistent, check')
    elif e.status == 'paga only' and (e.source_clones_seen_later >= ec['informative_clones'] and
                                      getattr(e, f'target_cells_after_{tps[0]}') >= ec['informative_target_cells']):
        keep, why = False, (f'paga only, clonal evidence against ({e.clonal_share:.1%} of {e.source_clones_seen_later} '
                            f'{e.source} clones reach {e.target})')
    elif e.status in ('paga only', 'no clonal data'):
        keep = consistent
        why = f'{e.status}, ' + ('tree-consistent' if consistent else
                                 f'not tree-consistent ({levels.loc[e.target, "level"]} not within {levels.loc[e.source, "level"]})'
                                 if lev[e.target] > lev[e.source] or not lev[e.target] <= lev[e.source] and reached else
                                 f'not tree-consistent ({e.source} clones do not reach {"+".join(sorted(fate_of_pop[e.target]))})')
    else:
        keep, why = False, e.status
    dec.append({'keep': int(keep), 'tree_consistent': int(consistent), 'reason': why})
edges = pd.concat([edges.drop(columns=[c for c in ['use'] if c in edges]), pd.DataFrame(dec)], axis=1)
edges.to_csv(out / 'transition_edges.csv', index=False)

g = pd.DataFrame(0, index=pops, columns=pops)
for e in edges[edges.keep == 1].itertuples():
    g.loc[e.source, e.target] = 1
g.to_csv(out / 'transition_graph.csv')
reach = shortest_path(g.values.astype(float), directed=True, unweighted=True)[0]
unreached = [p for p, d in zip(pops, reach) if not np.isfinite(d)]

# figure: consensus tree, clade support, transition graph on the PAGA layout
fig = plt.figure(figsize=(16, 7.5))
ax = fig.add_axes([0.04, 0.12, 0.22, 0.8])
col = {f: cfg.get('colors', {}).get(next((p for p in cfg['terminal'] if fate_of_pop[p] == {f}), ''), 'k') for f in fates}
dd = dendrogram(z, labels=[short.get(f, f) for f in fates], orientation='left', ax=ax, color_threshold=0,
                above_threshold_color='0.25')
by_short = {short.get(f, f): f for f in fates}
for t in ax.get_yticklabels():
    t.set_color(col[by_short[t.get_text()]])
    t.set_fontweight('bold')
node_y = {fates.index(by_short[lab]): 5 + 10 * i for i, lab in enumerate(dd['ivl'])}
members = {i: frozenset([f]) for i, f in enumerate(fates)}
for i, (a, b, h, _) in enumerate(z):
    node_y[n + i] = (node_y[int(a)] + node_y[int(b)]) / 2
    members[n + i] = members[int(a)] | members[int(b)]
    ax.text(h, node_y[n + i] + 1.5, f'{sum(members[n + i] in method_clades[m] for m in methods)}/3', fontsize=7,
            ha='center', color='tab:red')
ax.set_xlabel('1 - consensus similarity')
ax.set_title('consensus fate tree\n(red: branch found by n of CARTA, CoSpar, PAGA)\n'
             f'without PAGA (CARTA + CoSpar): {"same branches" if same_np else "different branches"}', fontsize=9)
ax.spines[['top', 'right', 'left']].set_visible(False)

ax = fig.add_axes([0.32, 0.05, 0.66, 0.88])
pos = pd.read_csv(out / 'paga_node_positions.csv', index_col=0)
style = {'agree': ('k', '-'), 'clonal only': ('tab:blue', '-'), 'paga only': ('tab:orange', '--'),
         'no clonal data': ('0.5', ':')}
for e in edges[edges.keep == 1].itertuples():
    (x0, y0), (x1, y1) = pos.loc[e.source].values[:2], pos.loc[e.target].values[:2]
    c, ls = style.get(e.status, ('r', '-'))
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle='-|>', color=c, ls=ls, lw=1.4, shrinkA=14, shrinkB=14, mutation_scale=12))
for p in pops:
    x, y = pos.loc[p].values[:2]
    ax.scatter(x, y, s=420, color=cfg.get('colors', {}).get(p, '0.5'), edgecolor='k', lw=0.6, zorder=3)
    ax.text(x, y - 0.045 * (pos.values[:, 1].max() - pos.values[:, 1].min()), p, ha='center', va='top', fontsize=7)
for s, (c, ls) in style.items():
    ax.plot([], [], color=c, ls=ls, label=s)
ax.legend(frameon=False, fontsize=8, loc='upper left', title='edge evidence', title_fontsize=8)
ax.set_title(f'transition graph from the consensus tree ({int(g.values.sum())} edges)'
             + (f'; not reached: {", ".join(unreached)}' if unreached else ''), fontsize=10)
ax.axis('off')
fig.savefig(out / 'consensus_tree.pdf', metadata={'CreationDate': None})

# a population is drawn under the parent with the largest clonal share (no clonal data: maturation step, first)
share = {(e.source, e.target): (np.inf if np.isnan(e.clonal_share) else e.clonal_share) for e in edges.itertuples()}
kept = [(e.source, e.target) for e in edges[edges.keep == 1].itertuples()]
hierarchy_plot.draw(kept, pops[0], cfg.get('hierarchy_order', pops), cfg.get('abbr', {}), cfg.get('colors', {}), out / 'transition_tree.pdf',
                    'HSPC differentiation hierarchy tree (CARTA + CoSpar + PAGA consensus)', share)

pd.set_option('display.width', 250)
print(cons.round(2).to_string(), '\n')
print(cl_tab.to_string(index=False))
print(f'consensus tree without PAGA: {"same branches" if same_np else "different branches"}\n')
print(levels.drop(columns='_level').to_string(), '\n')
print(edges[['source', 'target', 'status', 'clonal_share', 'paga', 'keep', 'reason']].to_string(index=False))
print(f'\ntransition graph: {int(g.values.sum())} edges; not reached from {pops[0]}: {unreached or "none"}')
if cfg.get('graph') and isinstance(cfg['graph'], dict):
    cfg_edges = {(a, b) for a, bs in cfg['graph'].items() for b in bs}
    new = {(e.source, e.target) for e in edges[edges.keep == 1].itertuples()}
    print('in the transition graph, not in config graph:', sorted(new - cfg_edges) or 'none')
    print('in config graph, not in the transition graph:', sorted(cfg_edges - new) or 'none')
