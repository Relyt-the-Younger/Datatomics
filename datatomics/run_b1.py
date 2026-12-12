"""B1 runner (results/B1_PREREGISTRATION.md). python -m datatomics.run_b1"""
import json
import os
from itertools import combinations_with_replacement
from multiprocessing import Pool

import numpy as np

from datatomics.boundworld import BWorld

OUT = 'results/b1'
L = 64


def rewind(args):
    mode, seed = args
    w = BWorld(L, mode, 6, 0.15, 0.05, 0.25, seed)
    s = w.snapshot(); e0 = w.energy(); d0 = w.digiton_counts(); drift = []
    for k in range(50):
        w.run(1000)
        if w.energy() != e0 or w.digiton_counts() != d0:
            drift.append(w.t)
    w.rewind(50_000)
    return dict(mode=mode, seed=seed, exact=bool(w.same(s)), drift=drift[:5], hops=int(w.stats[3]))


def atoms_info(w):
    sl = w.slots()
    full = sl[(sl > 0).sum(axis=1) == 4] - 1          # digit values 0..3
    comps = {}
    intr = []
    noble = 0
    for row in full:
        key = ''.join(str(x) for x in sorted(row))
        comps[key] = comps.get(key, 0) + 1
        e = 0
        for k in range(4):
            a, b = row[k], row[(k + 1) % 4]
            if a ^ b == 3:
                e += 2 if a in (0, 3) else 1
        intr.append(e)
        if e == 8 or (e == 4 and all(row[k] ^ row[(k + 1) % 4] == 3 for k in range(4))):
            noble += 1
    return dict(n_full=int(len(full)), compositions=comps, intrinsic_hist=np.bincount(intr, minlength=9).tolist(),
                noble=noble)


def random_intrinsic(digit_counts, n, rng):
    pool = np.repeat(np.arange(4), digit_counts)
    intr = []
    for _ in range(n):
        row = rng.choice(pool, 4, replace=False)
        e = 0
        for k in range(4):
            a, b = row[k], row[(k + 1) % 4]
            if a ^ b == 3:
                e += 2 if a in (0, 3) else 1
        intr.append(e)
    return np.bincount(intr, minlength=9).tolist()


def condense(args):
    mode, seed = args
    w = BWorld(L, mode, 6, 0.0, 0.025, 0.1, seed)
    traj = []
    for k in range(24):
        w.run(25_000)
        traj.append(dict(t=w.t, F=w.full_fraction(), n=w.quanta() / (4 * L * L), sizes=w.cell_size_hist()))
    info = atoms_info(w)
    rng = np.random.default_rng(seed)
    return dict(mode=mode, seed=seed, F=traj[-1]['F'], n_end=traj[-1]['n'], traj=traj, digitons=w.digiton_counts(),
                hops=int(w.stats[3]), atoms=info, random_intrinsic=random_intrinsic(w.digiton_counts(), 2000, rng))


def stability(args):
    mode, n0, seed = args
    w = BWorld(L, mode, 6, 0.1, 0.0, n0, seed)
    F0 = w.full_fraction()
    traj = []
    for k in range(12):
        w.run(50_000)
        traj.append(dict(t=w.t, F=w.full_fraction(), n=w.quanta() / (4 * L * L)))
    return dict(mode=mode, n0=n0, seed=seed, F0=F0, F=traj[-1]['F'], n_end=traj[-1]['n'], traj=traj,
                hops=int(w.stats[3]))


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    modes = ('flat', 'comp', 'none')
    with Pool(4) as pool:
        rw = pool.map(rewind, [(m, s) for m in modes for s in range(3)])
        print('rewinds', [(r['mode'], r['exact'], r['drift']) for r in rw], flush=True)
        cond = pool.map(condense, [(m, s) for m in modes for s in range(4)])
        Fm = {m: [c['F'] for c in cond if c['mode'] == m] for m in modes}
        print('condense', {m: [round(x, 3) for x in v] for m, v in Fm.items()}, flush=True)
        stab = pool.map(stability, [(m, n0, s) for m in modes for n0 in (0.1, 0.25, 0.4) for s in range(3)])
    passing = []
    for m in ('flat', 'comp'):
        ok = np.mean(Fm[m]) >= 0.25 and all(Fm[m][s] - Fm['none'][s] >= 0.20 for s in range(4))
        if ok:
            passing.append(m)
    o_rw = all(r['exact'] and not r['drift'] for r in rw)
    verdict = 'PASS' if (passing and o_rw) else 'KILL'
    out = dict(verdict=verdict, passing_arms=passing, rewind_ok=o_rw, rewinds=rw,
               condense_F={m: Fm[m] for m in modes},
               stability_F={f'{m}_{n0}': [x['F'] for x in stab if x['mode'] == m and x['n0'] == n0]
                            for m in modes for n0 in (0.1, 0.25, 0.4)},
               condense=cond, stability=stab)
    with open(f'{OUT}/B1.json', 'w') as f:
        json.dump(out, f, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps({k: v for k, v in out.items() if k in ('verdict', 'passing_arms', 'rewind_ok', 'condense_F', 'stability_F')}, indent=1))
