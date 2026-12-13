"""T2 runner (results/T2_PREREGISTRATION.md): triangle world, edge contacts only.
Null and corner arms are read from results/t1/T1.json. python -m datatomics.run_t2"""
import json
import os
from collections import Counter
from multiprocessing import Pool

from datatomics.triworld import TWorld
from datatomics.run_t1 import CONDS, L, kind, shape, is_tet_net, charge, jacc

OUT = 'results/t2'


def nbrs(x, y, o):
    if o == 0:
        return [(x, y, 1), (x - 1, y, 1), (x, y - 1, 1)]
    return [(x, y, 0), (x + 1, y, 0), (x, y + 1, 0)]


def is_ring(key):
    """6 triangles, each edge-joined to exactly 2 others = hexagon around one vertex."""
    if len(key) != 6:
        return False
    pos = {(x, y, o) for x, y, o, v in key}
    return all(sum(n in pos for n in nbrs(*p)) == 2 for p in pos)


def rewind(seed):
    w = TWorld(L, 0.1, 0.2, seed, force=True, rule='edge')
    s = w.snapshot(); e0 = w.energy(); k0 = w.kinds(); drift = []
    for i in range(50):
        w.run(1000)
        if w.energy() != e0 or w.kinds() != k0:
            drift.append(w.t)
    w.rewind(50_000)
    return dict(seed=seed, exact=bool(w.same(s)), drift=drift[:5])


def run(args):
    dens, f0, seed = args
    w = TWorld(L, dens, f0, seed, force=True, rule='edge')
    traj = []; kinds = Counter(); big = 0; tot = 0; four = 0; tets = 0; six = 0; rings = 0
    qs = Counter(); shapes4 = Counter(); shapes6 = Counter()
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
                    shapes4[shape(key)] += 1
                if s == 6:
                    six += 1
                    rings += is_ring(key)
                    shapes6[shape(key)] += 1
    top = [list(map(list, kk)) for kk, c in kinds.most_common(10)]
    return dict(density=dens, field0=f0, seed=seed, share3=big / tot, n_end=traj[-1]['n'], traj=traj,
                top10=top, top10_counts=[c for kk, c in kinds.most_common(10)], four=four, tet=tets,
                six=six, ring=rings, big_charge=sorted(qs.items()), distinct_kinds=len(kinds),
                shapes4=[[list(map(list, s)), c] for s, c in shapes4.most_common(5)],
                shapes6=[[list(map(list, s)), c] for s, c in shapes6.most_common(3)])


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    t1 = json.load(open('results/t1/T1.json'))['runs']
    with Pool(4) as pool:
        rw = pool.map(rewind, range(3))
        print('rewinds', rw, flush=True)
        res = pool.map(run, [(d, f, s) for d, f in CONDS for s in range(4)])
    summ = {}; p1 = True; p2_any = False; p3_n = 0
    for d, f in CONDS:
        c = f'{d}_{f}'
        E = sorted([r for r in res if r['density'] == d and r['field0'] == f], key=lambda r: r['seed'])
        N = sorted([r for r in t1 if r['density'] == d and r['field0'] == f and not r['force']], key=lambda r: r['seed'])
        C = sorted([r for r in t1 if r['density'] == d and r['field0'] == f and r['force']], key=lambda r: r['seed'])
        diffs = [a['share3'] - b['share3'] for a, b in zip(E, N)]
        p1 = p1 and all(x >= 0.10 for x in diffs)
        je = jacc([set(tuple(map(tuple, k)) for k in r['top10']) for r in E])
        jn = jacc([set(tuple(map(tuple, k)) for k in r['top10']) for r in N])
        p2 = je >= 0.3 and je - jn >= 0.1
        p2_any = p2_any or p2
        share = lambda R: sum(r['tet'] for r in R) / max(1, sum(r['four'] for r in R))
        te, tn, tc = share(E), share(N), share(C)
        p3 = te >= 1.5 * tn and te > tc and te > 0
        p3_n += p3
        summ[c] = dict(share3_edge=[r['share3'] for r in E], share3_null=[r['share3'] for r in N],
                       share3_corner=[r['share3'] for r in C], diff=diffs, jaccard_edge=je, jaccard_null=jn,
                       P2=p2, tet_edge=te, tet_null=tn, tet_corner=tc, P3=p3,
                       ring_share6=sum(r['ring'] for r in E) / max(1, sum(r['six'] for r in E)),
                       n_end_edge=[r['n_end'] for r in E])
    rw_ok = all(r['exact'] and not r['drift'] for r in rw)
    out = dict(P1=bool(p1), P2=bool(p2_any), P3=bool(p3_n >= 2), rewind_ok=rw_ok,
               verdict='KILL' if not (p1 and rw_ok) else 'PASS (P1)', conditions=summ, rewinds=rw, runs=res)
    with open(f'{OUT}/T2.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps({k: v for k, v in out.items() if k not in ('runs', 'rewinds')}, indent=1, default=str))
