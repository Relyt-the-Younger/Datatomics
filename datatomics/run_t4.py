"""T4 runner (results/T4_PREREGISTRATION.md): saturating rims. python -m datatomics.run_t4"""
import json
import os
from collections import Counter
from multiprocessing import Pool

from datatomics.triworld import TWorld
from datatomics.run_t3 import run, FIELDS, SEEDS, L

OUT = 'results/t4'
DENS = (0.05, 0.1)
ARMS = ('sat', 'satcore')


def rewind(args):
    rule, seed = args
    w = TWorld(L, 0.1, 0.1, seed, rule=rule)
    s = w.snapshot(); e0 = w.energy(); drift = []
    for i in range(50):
        w.run(1000)
        if w.energy() != e0:
            drift.append(w.t)
    w.rewind(50_000)
    return dict(rule=rule, seed=seed, exact=bool(w.same(s)), drift=drift[:5])


def summarise(R):
    per = {}
    for d in DENS:
        for f in FIELDS:
            S = [r for r in R if r['density'] == d and r['field0'] == f]
            m = Counter()
            for r in S:
                m.update(r['mass'])
            tm = sum(m.values())
            per[f'{d}_{f}'] = dict(T=sum(r['T_end'] for r in S) / len(S), mass={k: v / tm for k, v in m.items()},
                                   rings=[r['n_rings'] for r in S], survival=[r['survival'] for r in S],
                                   neutral=[r['neutral_obs'] for r in S])
    peak = max(per.items(), key=lambda kv: kv[1]['mass'].get('ring', 0))
    return dict(peak_condition=peak[0], peak_ring_mass=peak[1]['mass'].get('ring', 0), conditions=per)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    with Pool(4) as pool:
        rw = pool.map(rewind, [(r, s) for r in ARMS for s in range(2)])
        print('rewinds', rw, flush=True)
        jobs = sorted([(d, f, s, r) for r in ARMS for d in DENS for f in FIELDS for s in SEEDS], key=lambda j: -j[0])
        res = pool.map(run, jobs, chunksize=1)
    summ = {'edge': summarise(json.load(open('results/t3/T3.json'))['runs']),
            'core3': summarise([r for r in json.load(open('results/t3/T3c.json'))['runs'] if r['rule'] == 'core3'])}
    for a in ARMS:
        summ[a] = summarise([r for r in res if r['rule'] == a])
    rw_ok = all(r['exact'] and not r['drift'] for r in rw)
    ep = summ['edge']['peak_ring_mass']
    G1 = {a: bool(rw_ok and summ[a]['peak_ring_mass'] >= 0.10 and summ[a]['peak_ring_mass'] >= 2 * ep) for a in ARMS}
    G2 = {a: [c for c, v in summ[a]['conditions'].items() if v['mass'].get('ring', 0) > v['mass'].get('sheet', 0)]
          for a in ARMS}
    out = dict(rewind_ok=rw_ok, G1=G1, G2=G2, summary=summ, rewinds=rw, runs=res)
    with open(f'{OUT}/T4.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps(dict(rewind_ok=rw_ok, G1=G1, G2=G2,
                          peaks={a: (summ[a]['peak_condition'], summ[a]['peak_ring_mass']) for a in summ}), indent=1))
