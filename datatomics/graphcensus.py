"""Geometry-blind structure census.

Everything here works on a CONTACT GRAPH and never looks at coordinates, so the same tools run on the
square world, the triangle world, or a future networked space where neighbours are links, not grid cells.

A snapshot is:
  labels : list of node labels (hashable; e.g. a digiton's bit pattern)
  edges  : list of (i, j, elabel) contacts (elabel says which faces touch; may be None)
An energy function energy(li, lj, elabel) -> number (negative = attractive) may be supplied; if not,
a per-edge energy list can be passed instead.

Outputs:
  clusters        bound components (union-find over edges with energy < 0, or all contacts)
  kind            Weisfeiler-Lehman hash of a cluster: same for isomorphic clusters, coordinate-free
  topo_class      'small' (< 3 nodes), 'tree' (no cycles), 'ring' (exactly one cycle), 'net' (2+ cycles)
  diversity       effective number of kinds (exp Shannon), mass share per topo class
  recurrence      mean pairwise Jaccard of top-k kinds across replicate worlds
  enrichment      observed kind counts vs a label-shuffled null on the same graph
  boltzmann       ln(observed / shuffled contact counts) against energy: slope ~ -1/T if contacts are
                  thermal (independent-pair approximation; saturates in dense cold worlds, see R3/R3b)
"""
import hashlib
import math
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np


# ---------------------------------------------------------------- basic graph pieces

def _find(p, i):
    while p[i] != i:
        p[i] = p[p[i]]
        i = p[i]
    return i


def clusters(n, edges, bound=None):
    """Components of n nodes over the edges whose index passes `bound` (default: all). Returns list of
    (node list, edge index list)."""
    p = list(range(n))
    for k, (i, j, _) in enumerate(edges):
        if bound is None or bound[k]:
            a, b = _find(p, i), _find(p, j)
            if a != b:
                p[a] = b
    nodes = defaultdict(list); eds = defaultdict(list)
    for i in range(n):
        nodes[_find(p, i)].append(i)
    for k, (i, j, _) in enumerate(edges):
        if bound is None or bound[k]:
            eds[_find(p, i)].append(k)
    return [(nodes[r], eds.get(r, [])) for r in nodes]


def _h(s):
    return hashlib.blake2b(s.encode(), digest_size=8).hexdigest()


def kind(nodes, eidx, labels, edges, rounds=3):
    """Weisfeiler-Lehman hash of a cluster (node and edge labels included). Isomorphic clusters always
    get the same hash; different clusters almost always differ (WL cannot split some regular graphs)."""
    idx = {v: k for k, v in enumerate(nodes)}
    nb = [[] for _ in nodes]
    for k in eidx:
        i, j, el = edges[k]
        nb[idx[i]].append((idx[j], str(el)))
        nb[idx[j]].append((idx[i], str(el)))
    col = [_h(str(labels[v])) for v in nodes]
    hist = [Counter(col)]
    for _ in range(rounds):
        col = [_h(col[a] + '|' + ','.join(sorted(el + ':' + col[b] for b, el in nb[a]))) for a in range(len(nodes))]
        hist.append(Counter(col))
    return _h(';'.join(','.join(f'{c}x{n}' for c, n in sorted(h.items())) for h in hist))


def topo_class(n_nodes, n_edges):
    if n_nodes < 3:
        return 'small'
    cyc = n_edges - n_nodes + 1
    return 'tree' if cyc == 0 else ('ring' if cyc == 1 else 'net')


# ---------------------------------------------------------------- census

def census(labels, edges, energies=None, energy=None, bound_only=True, min_size=3):
    """One snapshot. Returns dict with kind counts (clusters >= min_size), mass by topo class, sizes."""
    if energies is None and energy is not None:
        energies = [energy(labels[i], labels[j], el) for i, j, el in edges]
    bound = [e < 0 for e in energies] if (bound_only and energies is not None) else None
    kinds = Counter(); mass = Counter(); sizes = Counter()
    for nodes, eidx in clusters(len(labels), edges, bound):
        s = len(nodes)
        sizes[s] += 1
        mass[topo_class(s, len(eidx))] += s
        if s >= min_size:
            kinds[kind(nodes, eidx, labels, edges)] += 1
    return dict(kinds=kinds, mass=mass, sizes=sizes, n=len(labels))


def diversity(kinds, mass):
    tot = sum(kinds.values())
    H = -sum(c / tot * math.log(c / tot) for c in kinds.values()) if tot else 0.0
    tm = sum(mass.values())
    return dict(eff_kinds=math.exp(H), n_kinds=len(kinds),
                class_share={k: v / tm for k, v in mass.items()} if tm else {},
                dominant=max(mass, key=mass.get) if mass else None)


def recurrence(kind_counters, k=5):
    tops = [set(c for c, _ in kc.most_common(k)) for kc in kind_counters if kc]
    vals = [len(a & b) / len(a | b) for a, b in combinations(tops, 2) if a | b]
    return float(np.mean(vals)) if vals else 0.0


def enrichment(labels, edges, energy, rng, n=10, **kw):
    """Observed kind counts against the mean over label shuffles (same graph, same label multiset)."""
    obs = census(labels, edges, energy=energy, **kw)['kinds']
    null = Counter()
    for _ in range(n):
        lab = [labels[i] for i in rng.permutation(len(labels))]
        null.update(census(lab, edges, energy=energy, **kw)['kinds'])
    return {c: (o, null.get(c, 0) / n) for c, o in obs.items()}


def boltzmann(labels, edges, energy, rng, n=10):
    """Per contact energy value: (observed count, shuffled count). Fit ln(obs/shuf) = a - e/T."""
    obs = Counter(energy(labels[i], labels[j], el) for i, j, el in edges)
    sh = Counter()
    for _ in range(n):
        lab = [labels[i] for i in rng.permutation(len(labels))]
        sh.update(energy(lab[i], lab[j], el) for i, j, el in edges)
    pts = [(e, obs[e], sh[e] / n) for e in sorted(set(obs) | set(sh)) if obs[e] > 0 and sh[e] > 0]
    if len(pts) >= 2:
        x = np.array([e for e, _, _ in pts], float); y = np.log([o / s for _, o, s in pts])
        slope = float(np.polyfit(x, y, 1)[0])
    else:
        slope = None
    return dict(points=pts, slope=slope, T_fit=(-1 / slope if slope else None))


# ---------------------------------------------------------------- adapters (the only geometry-aware part)

def triworld_graph(w):
    """Contact graph of a TWorld: nodes = filled triangles (label = digiton value 1..8), edges = shared
    edges (elabel = (corner of the up triangle, corner of the down triangle) for both contact points)."""
    L = w.L
    UP = w.UP; DN = w.DN
    nid = {}
    labels = []
    for arr, o in ((UP, 0), (DN, 1)):
        for s in np.nonzero(arr)[0]:
            nid[(o, int(s))] = len(labels)
            labels.append(int(arr[s]))
    edges = []
    for s in np.nonzero(UP)[0]:
        x, y = s % L, s // L
        for dsite, el in (((y * L + x), ((1, 2), (2, 1))),
                          ((y * L + (x - 1) % L), ((0, 2), (2, 0))),
                          ((((y - 1) % L) * L + x), ((0, 1), (1, 0)))):
            if DN[dsite]:
                edges.append((nid[(0, int(s))], nid[(1, int(dsite))], el))
    return labels, edges


def tri_edge_energy(lu, ld, el):
    """Edge-contact rule as a label function (up label, down label, corner pairs)."""
    e = 0
    for cu, cd in el:
        e += 1 if (((lu - 1) >> cu) & 1) == (((ld - 1) >> cd) & 1) else -1
    return e
