"""T3c runner (results/T3c_PREREGISTRATION.md): strong-core arms. python -m datatomics.run_t3c"""
import json
import os
from collections import Counter
from multiprocessing import Pool

from datatomics.triworld import TWorld
from datatomics.run_t3 import run, DENS, FIELDS, SEEDS, L

OUT = 'results/t3'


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


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    with Pool(4) as pool:
        rw = pool.map(rewind, [(r, s) for r in ('core1', 'core3') for s in range(2)])
        print('rewinds', rw, flush=True)
        jobs = sorted([(d, f, s, r) for r in ('core1', 'core3') for d in DENS for f in FIELDS for s in SEEDS],
                      key=lambda j: -j[0])
        res = pool.map(run, jobs, chunksize=1)
    edge = json.load(open(f'{OUT}/T3.json'))['runs']
    summ = {}
    for rule, R in (('edge', edge), ('core1', [r for r in res if r['rule'] == 'core1']),
                    ('core3', [r for r in res if r['rule'] == 'core3'])):
        per = {}
        for d in DENS:
            for f in FIELDS:
                S = [r for r in R if r['density'] == d and r['field0'] == f]
                m = Counter()
                for r in S:
                    m.update(r['mass'])
                tm = sum(m.values())
                per[f'{d}_{f}'] = dict(T=sum(r['T_end'] for r in S) / len(S),
                                       mass={k: v / tm for k, v in m.items()},
                                       rings=[r['n_rings'] for r in S],
                                       survival=[r['survival'] for r in S])
        peak = max(per.items(), key=lambda kv: kv[1]['mass'].get('ring', 0))
        summ[rule] = dict(peak_condition=peak[0], peak_ring_mass=peak[1]['mass'].get('ring', 0), conditions=per)
    ep = summ['edge']['peak_ring_mass']
    rw_ok = all(r['exact'] and not r['drift'] for r in rw)
    gap = {r: bool(rw_ok and summ[r]['peak_ring_mass'] >= 0.10 and summ[r]['peak_ring_mass'] >= 2 * ep)
           for r in ('core1', 'core3')}
    out = dict(rewind_ok=rw_ok, gap_opens=gap, summary=summ, rewinds=rw, runs=res)
    with open(f'{OUT}/T3c.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps(dict(rewind_ok=rw_ok, gap_opens=gap,
                          peaks={r: (summ[r]['peak_condition'], summ[r]['peak_ring_mass']) for r in summ}), indent=1))
