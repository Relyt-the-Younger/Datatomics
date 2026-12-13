"""T1 runner (results/T1_PREREGISTRATION.md). python -m datatomics.run_t1"""
import json
import os
from collections import Counter
from itertools import combinations
from multiprocessing import Pool

import numpy as np

from datatomics.triworld import TWorld

OUT = 'results/t1'
L = 64
CONDS = [(0.1, 0.05), (0.1, 0.2), (0.05, 0.02)]


def ones(v):
    p = v - 1
    return (p & 1) + ((p >> 1) & 1) + ((p >> 2) & 1)


def kind(key):
    return tuple((x, y, o, ones(v)) for x, y, o, v in key)


def shape(key):
    return tuple((x, y, o) for x, y, o, v in key)


def is_tet_net(key):
    if len(key) != 4:
        return False
    pos = {(x, y, o) for x, y, o, v in key}
    for (x, y, o) in pos:
        if o == 1:   # down(x, y) with up(x, y), up(x+1, y), up(x, y+1)
            if {(x, y, 0), (x + 1, y, 0), (x, y + 1, 0)} <= pos:
                return True
        else:        # up(x, y) with down(x, y), down(x-1, y), down(x, y-1)
            if {(x, y, 1), (x - 1, y, 1), (x, y - 1, 1)} <= pos:
                return True
    return False


def charge(key):
    q = 0
    for x, y, o, v in key:
        k = ones(v)
        q += (3 - k) - k
    return q


def rewind(args):
    force, seed = args
    w = TWorld(L, 0.1, 0.2, seed, force=force, rule='corner')
    s = w.snapshot(); e0 = w.energy(); k0 = w.kinds(); drift = []
    for i in range(50):
        w.run(1000)
        if w.energy() != e0 or w.kinds() != k0:
            drift.append(w.t)
    w.rewind(50_000)
    return dict(force=force, seed=seed, exact=bool(w.same(s)), drift=drift[:5])


def run(args):
    dens, f0, force, seed = args
    w = TWorld(L, dens, f0, seed, force=force, rule='corner')
    traj = []; kinds = Counter(); big = 0; tot = 0; four = 0; tets = 0; qs = Counter()
    for k in range(12):
        w.run(25_000)
        cl = w.clusters()
        sizes = Counter(min(s, 12) for _, s in cl)
        n = w.quanta() / (4 * L * L)
        traj.append(dict(t=w.t, U=w.U(), n=n, sizes=sorted(sizes.items())))
        if k >= 8:
            for key, s in cl:
                tot += s
                if s >= 3:
                    big += s
                    kinds[kind(key)] += 1
                    qs[charge(key)] += 1
                if s == 4:
                    four += 1
                    tets += is_tet_net(key)
    top = [list(map(list, kk)) for kk, c in kinds.most_common(10)]
    topc = [c for kk, c in kinds.most_common(10)]
    return dict(density=dens, field0=f0, force=force, seed=seed, share3=big / tot, n_end=traj[-1]['n'],
                traj=traj, top10=top, top10_counts=topc, four=four, tet=tets,
                big_charge=sorted(qs.items()), distinct_kinds=len(kinds))


def jacc(sets):
    vals = [len(a & b) / len(a | b) for a, b in combinations(sets, 2) if a | b]
    return float(np.mean(vals)) if vals else 0.0


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    with Pool(4) as pool:
        rw = pool.map(rewind, [(fo, s) for fo in (True, False) for s in range(3)])
        print('rewinds', rw, flush=True)
        res = pool.map(run, [(d, f, fo, s) for d, f in CONDS for fo in (True, False) for s in range(4)])
    summ = {}
    p1 = True; p2_any = False; p3_n = 0
    for d, f in CONDS:
        c = f'{d}_{f}'
        F = [r for r in res if r['density'] == d and r['field0'] == f and r['force']]
        N = [r for r in res if r['density'] == d and r['field0'] == f and not r['force']]
        F.sort(key=lambda r: r['seed']); N.sort(key=lambda r: r['seed'])
        diffs = [a['share3'] - b['share3'] for a, b in zip(F, N)]
        p1 = p1 and all(x >= 0.10 for x in diffs)
        jf = jacc([set(tuple(map(tuple, k)) for k in r['top10']) for r in F])
        jn = jacc([set(tuple(map(tuple, k)) for k in r['top10']) for r in N])
        p2 = jf >= 0.3 and jf - jn >= 0.1
        p2_any = p2_any or p2
        tf = sum(r['tet'] for r in F) / max(1, sum(r['four'] for r in F))
        tn = sum(r['tet'] for r in N) / max(1, sum(r['four'] for r in N))
        p3 = tf >= 1.5 * tn and tf > 0
        p3_n += p3
        summ[c] = dict(share3_force=[r['share3'] for r in F], share3_null=[r['share3'] for r in N],
                       diff=diffs, jaccard_force=jf, jaccard_null=jn, P2=p2, tet_share_force=tf,
                       tet_share_null=tn, P3=p3, n_end_force=[r['n_end'] for r in F],
                       n_end_null=[r['n_end'] for r in N])
    rw_ok = all(r['exact'] and not r['drift'] for r in rw)
    out = dict(P1=bool(p1), P2=bool(p2_any), P3=bool(p3_n >= 2), rewind_ok=rw_ok,
               verdict='KILL' if not (p1 and rw_ok) else 'PASS (P1)', conditions=summ, rewinds=rw, runs=res)
    with open(f'{OUT}/T1.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps({k: v for k, v in out.items() if k not in ('runs', 'rewinds')}, indent=1, default=str))
