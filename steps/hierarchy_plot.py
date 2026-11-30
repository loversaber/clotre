"""Hierarchy tree plot of a transition graph, in the style of hspc_differentiation_hierarchy_tree_polished_260409.pdf
(fenleiqi_corrected_260331.ipynb, cell 7): tidy top-down tree, children ordered left to right, all edges one style.
Level of a node = longest path from the root (every edge points down); a node with several parents is laid out under
the parent with the largest `weight` (edge -> number, e.g. clonal share), then the deepest one; an edge that would cross another node is drawn slightly curved.

draw(edges, root, order, labels, colors, path, title, weight): edges = [(source, target)], order = populations left to right
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from matplotlib.colors import to_rgb

edge_color = '#4A4A4A'
internal_color = '#9AA0A6'


def dark(c):
    r, g, b = to_rgb(c)
    return 0.299 * r + 0.587 * g + 0.114 * b < 0.45


def near_curve(a, b, rad, c, r=0.35):
    """the edge a -> b, drawn as matplotlib arc3 with this rad, passes within r of node c"""
    a, b, c = map(np.asarray, (a, b, c))
    d = b - a
    ctrl = (a + b) / 2 + rad * np.array([d[1], -d[0]])
    t = np.linspace(0.08, 0.92, 60)[:, None]
    curve = (1 - t) ** 2 * a + 2 * (1 - t) * t * ctrl + t ** 2 * b
    return np.min(np.linalg.norm(curve - c, axis=1)) < r


def layout(g, root, order, weight=None):
    rank = {p: i for i, p in enumerate(order)}
    # nodes without a parent (not reached from the root) start their own tree, to the right of the root's
    roots = [root] + sorted([v for v in g if v != root and g.in_degree(v) == 0], key=lambda v: rank.get(v, 99))
    depth = {}  # longest path from a root, so that every edge points down
    for v in nx.topological_sort(g):
        depth[v] = 1 + max((depth[u] for u in g.predecessors(v)), default=-1)
    weight = weight or {}
    parents = {v: sorted(g.predecessors(v), key=lambda u: (-weight.get((u, v), 0), -depth[u], rank.get(u, 99)))
               for v in g if v not in roots}
    primary = {v: ps[0] for v, ps in parents.items()}
    kids = {u: sorted([v for v, p in primary.items() if p == u], key=lambda v: rank.get(v, 99)) for u in g}
    pos = {}

    def assign(u, left, d):
        ks = kids[u]
        if not ks:
            pos[u] = (left + 0.5, -d)
            return left + 1
        cur, centers = left, []
        for k in ks:
            nxt = assign(k, cur, depth[k])
            centers.append((cur + nxt) / 2)
            cur = nxt
        pos[u] = (np.mean(centers), -d)
        return cur

    left = 0.0
    for r in roots:
        left = assign(r, left, 0) + 0.5
    return pos, roots[1:]


def draw(edges, root, order, labels, colors, path, title='HSPC differentiation hierarchy tree', weight=None):
    g = nx.DiGraph()
    g.add_edges_from(edges)
    pos, unreached = layout(g, root, order, weight)
    if unreached:
        title += '\nnot reached from ' + labels.get(root, root) + ': ' + ', '.join(labels.get(n, n) for n in unreached)
    pos = {labels.get(n, n): xy for n, xy in pos.items()}
    g = nx.relabel_nodes(g, labels)
    col = {labels.get(n, n): c for n, c in colors.items()}
    width = max(x for x, _ in pos.values()) - min(x for x, _ in pos.values())
    height = max(-y for _, y in pos.values())
    fig, ax = plt.subplots(figsize=(max(7, 0.75 * width + 2), max(4.5, 0.95 * height + 1.5)))
    for e in g.edges:
        others = [pos[n] for n in g if n not in e]
        rad = next((r for r in [0, 0.25, -0.25, 0.45, -0.45, 0.7, -0.7]
                    if not any(near_curve(pos[e[0]], pos[e[1]], r, c) for c in others)), 0.25)
        nx.draw_networkx_edges(g, pos, edgelist=[e], arrows=True, arrowstyle='-|>', arrowsize=14, edge_color=edge_color,
                               width=1.2, min_source_margin=12, min_target_margin=16,
                               connectionstyle=f'arc3,rad={rad}', ax=ax)
    nodes = list(g.nodes)
    nx.draw_networkx_nodes(g, pos, nodelist=nodes, node_color=[col.get(n, internal_color) for n in nodes],
                           node_size=900, edgecolors='white', linewidths=1.5, ax=ax)
    for n, (x, y) in pos.items():
        ax.text(x, y, n, ha='center', va='center', fontsize=min(8, 36 / len(n)), weight='bold',
                color='white' if dark(col.get(n, internal_color)) else 'black')
    ax.set_title(title, fontsize=13)
    ax.axis('off')
    fig.tight_layout()
    fig.savefig(path, bbox_inches='tight', metadata={'CreationDate': None})
    plt.close(fig)
