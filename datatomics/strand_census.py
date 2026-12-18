"""Analytic strand census (no soups): backbone vs pairing energy of short strands under each rule.
python -m datatomics.strand_census"""
import itertools
import json

import numpy as np

from datatomics.triworld import TWorld

L = 16
RULES = {'edge': ('edge', (0, 0, 0, 0)), 'lean': ('lean', (0, 0, 0, 0)),
         'pair': ('pair', (0, 0, 0, 0)), 'paircore3': ('paircore', (3, 0, 0, 0))}


def strip(n, orient, x0=6, y0=8):
    """n triangles alternating up/down: along a row (orient 'row') or a column (orient 'col')."""
    out = []
    for k in range(n):
        i = k // 2
        o = k % 2
        out.append((o, x0 + i, y0) if orient == 'row' else (o, x0, y0 + i))
    return out


def energy(w, cells, vals):
    w.UP[:] = 0; w.DN[:] = 0
    for (o, x, y), v in zip(cells, vals):
        (w.UP if o == 0 else w.DN)[y * L + x] = v
    return w.U()


def census(n, orient, rule, prm):
    w = TWorld(L, 0, 0, 0, rule=rule, prm=prm)
    T = strip(n, orient)
    P = [(o, x, y - 1) for o, x, y in T] if orient == 'row' else [(o, x - 1, y) for o, x, y in T]
    allv = list(itertools.product(range(1, 9), repeat=n))
    back = np.array([energy(w, T, v) for v in allv])
    best_back = back.min()
    tpls = [allv[i] for i in np.nonzero(back == best_back)[0]]
    rng = np.random.default_rng(0)
    cand = [tpls[i] for i in rng.permutation(len(tpls))[:256]]       # partner candidates (cap for speed)
    rows = []
    for t in [tpls[i] for i in rng.permutation(len(tpls))[:48]]:     # templates sampled (cap)
        bt = energy(w, T, t)
        best = None
        for p in cand:                        # partner must itself be a fully bound strand (same shape)
            bp = bt if False else energy(w, P, p)
            pair = energy(w, T + P, list(t) + list(p)) - bt - bp
            if best is None or pair < best:
                best = pair
        rows.append(best)
    rows = [r for r in rows if r is not None]
    pair_best = min(rows) if rows else None
    n_int = n - 1
    n_face = sum(1 for c in T if c[0] == 0) if orient == 'row' else sum(1 for c in T if c[0] == 1)
    return dict(n=n, orient=orient, rule=rule, backbone=int(best_back), backbone_per_bond=best_back / n_int,
                pairing=None if pair_best is None else int(pair_best),
                pairing_per_face_edge=None if pair_best is None else pair_best / max(1, n_face),
                n_templates=len(tpls), ratio_per_bond=None if not pair_best else (best_back / n_int) / (pair_best / max(1, n_face)))


if __name__ == '__main__':
    out = []
    for name, (rule, prm) in RULES.items():
        for orient in ('row', 'col'):
            for n in (3, 4, 5):
                r = census(n, orient, rule, prm); r['rule'] = name
                out.append(r)
                print(r, flush=True)
                json.dump(out, open('results/tc1/strand_census.json', 'w'), indent=1, default=float)
    json.dump(out, open('results/tc1/strand_census.json', 'w'), indent=1, default=float)
