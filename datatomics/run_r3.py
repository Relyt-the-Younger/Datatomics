"""R3 runner (results/R3_PREREGISTRATION.md). python -m datatomics.run_r3"""
import json
import os
from multiprocessing import Pool

import numpy as np

from datatomics.revworld import World, face_census, shuffled_census, total_bond

OUT = 'results/r3'


def run(args):
    md, n0, seed = args
    L = 64
    w = World(L, md, n0, seed, bonds=True)
    rng = np.random.default_rng(seed + 777)
    obs = np.zeros(4); exp = np.zeros(4); ns = []; snaps = []
    w.run(100_000)
    for k in range(51):
        if k:
            w.run(10_000)
        o = face_census(w.O, w.M, L); e = shuffled_census(w.O, w.M, L, rng, 5)
        n = w.quanta() / (4 * L * L)
        obs += o; exp += e; ns.append(n)
        snaps.append(dict(t=w.t, n=n, obs=o.tolist(), exp=e.tolist()))
    n = float(np.mean(ns))
    T = 1 / np.log((1 - n) / n)
    r = obs / exp
    lr = [float(np.log(r[c] / r[3])) for c in range(3)]
    return dict(matter=md, n0=n0, seed=seed, n=n, T=float(T), invT=float(1 / T), obs=obs.tolist(),
                exp=exp.tolist(), ln_ratio=dict(ionic=lr[0], covalent=lr[1], inert=lr[2]),
                snapshots=snaps)


def rewind(seed):
    w = World(64, 0.2, 0.2, seed, bonds=True)
    s = w.snapshot(); e0 = w.energy(); c0 = w.charge(); drift = []
    for k in range(50):
        w.run(1000)
        if w.energy() != e0 or w.charge() != c0:
            drift.append(w.t)
    w.rewind(50_000)
    return dict(seed=seed, exact=bool(w.same(s)), drift=drift[:5], exchanged=int(w.stats[2]))


def slope(xs, ys):
    b, a = np.polyfit(xs, ys, 1)
    return float(b), float(a)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    jobs = [(0.2, n0, s) for n0 in (0.02, 0.1, 0.2, 0.3, 0.4, 0.45) for s in range(3)]
    jobs += [(0.1, 0.02, s) for s in range(3)]
    with Pool(4) as pool:
        rw = pool.map(rewind, range(3))
        print('rewinds', rw, flush=True)
        res = pool.map(run, jobs)
    x = [r['invT'] for r in res]
    sl = {c: slope(x, [r['ln_ratio'][c] for r in res]) for c in ('ionic', 'covalent', 'inert')}
    o1_ion = 3 <= sl['ionic'][0] <= 5
    o1_cov = 1.5 <= sl['covalent'][0] <= 2.5
    o2 = -0.5 <= sl['inert'][0] <= 0.5
    o3 = all(r['exact'] and not r['drift'] for r in rw)
    if not o3 or (not o1_ion and not o1_cov):
        verdict = 'KILL'
    elif o1_ion and o1_cov:
        verdict = 'PASS'
    else:
        verdict = 'PARTIAL'
    summary = dict(verdict=verdict, slopes={c: dict(slope=v[0], intercept=v[1]) for c, v in sl.items()},
                   O1_ionic=o1_ion, O1_covalent=o1_cov, O2_inert=o2, O3_rewind=o3, rewinds=rw,
                   runs=[{k: v for k, v in r.items() if k != 'snapshots'} for r in res])
    with open(f'{OUT}/R3.json', 'w') as f:
        json.dump(summary, f, indent=1)
    with open(f'{OUT}/R3_snapshots.json', 'w') as f:
        json.dump([dict(matter=r['matter'], n0=r['n0'], seed=r['seed'], snapshots=r['snapshots']) for r in res], f)
    print(json.dumps({k: v for k, v in summary.items() if k != 'runs'}, indent=1))
