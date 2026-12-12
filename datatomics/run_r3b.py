"""R3b runner (results/R3b_PREREGISTRATION.md). python -m datatomics.run_r3b"""
import json
import os
from multiprocessing import Pool

import numpy as np

from datatomics.revworld import World, face_census, shuffled_census
from datatomics.rev_mc import mc_steps, seed_mc

OUT = 'results/r3b'


def run(r):
    L = 64
    w = World(L, r['matter'], 0.0, r['seed'])
    seed_mc(r['seed'] + 4242)
    rng = np.random.default_rng(r['seed'] + 999)
    st = np.zeros(2, np.int64)
    mc_steps(w.M, w.O, L, r['T'], 6_000_000, st)
    obs = np.zeros(4); exp = np.zeros(4)
    for k in range(6):
        if k:
            mc_steps(w.M, w.O, L, r['T'], 1_200_000, st)
        obs += face_census(w.O, w.M, L); exp += shuffled_census(w.O, w.M, L, rng, 5)
    rr = obs / exp
    mc = dict(ionic=float(np.log(rr[0] / rr[3])), covalent=float(np.log(rr[1] / rr[3])),
              inert=float(np.log(rr[2] / rr[3])))
    return dict(matter=r['matter'], n0=r['n0'], seed=r['seed'], T=r['T'], rev=r['ln_ratio'], mc=mc,
                accept=int(st[0]), refuse=int(st[1]))


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    runs = json.load(open('results/r3/R3.json'))['runs']
    with Pool(4) as pool:
        res = pool.map(run, runs)
    out = dict(runs=res)
    ok = {}
    for c in ('ionic', 'covalent'):
        rv = np.array([x['rev'][c] for x in res]); mc = np.array([x['mc'][c] for x in res])
        mad = float(np.mean(np.abs(rv - mc))); b, a = np.polyfit(mc, rv, 1)
        out[c] = dict(mean_abs_diff=mad, signed_mean_diff=float(np.mean(rv - mc)), slope=float(b),
                      intercept=float(a))
        ok[c] = (bool(mad <= 0.20), bool(0.85 <= b <= 1.15))
    if all(all(v) for v in ok.values()):
        verdict = 'PASS'
    elif any(not any(v) for v in ok.values()):
        verdict = 'KILL'
    else:
        verdict = 'PARTIAL'
    out['verdict'] = verdict
    out['checks'] = {c: dict(O1=v[0], O2=v[1]) for c, v in ok.items()}
    with open(f'{OUT}/R3b.json', 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'runs'}, indent=1))
    for x in sorted(res, key=lambda x: x['T']):
        print('T %.2f rev ion %.2f mc %.2f | rev cov %.2f mc %.2f' % (x['T'], x['rev']['ionic'], x['mc']['ionic'], x['rev']['covalent'], x['mc']['covalent']))
