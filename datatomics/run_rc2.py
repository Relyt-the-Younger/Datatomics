"""RC2 runner (results/RC2_PREREGISTRATION.md). python -m datatomics.run_rc2"""
import json
import os
from multiprocessing import Pool

from datatomics.run_t3 import run
from datatomics.run_rc1 import summarise

OUT = 'results/rc1'
SEEDS = range(3)
DENS, F0 = 0.05, 0.1
ARMS = {'lean': ('lean', (0, 0, 0, 0)), 'paircore_w3': ('paircore', (3, 0, 0, 0)),
        'paircore_w6': ('paircore', (6, 0, 0, 0))}

if __name__ == '__main__':
    jobs = [(DENS, F0, s, r, list(p)) for r, p in ARMS.values() for s in SEEDS]
    with Pool(4) as pool:
        res = pool.map(run, jobs, chunksize=1)
    summ = {n: summarise([x for x in res if x['rule'] == r and tuple(x['prm']) == p]) for n, (r, p) in ARMS.items()}
    t4 = [r for r in json.load(open('results/t4/T4.json'))['runs']
          if r['rule'] == 'satcore' and r['density'] == DENS and r['field0'] == F0 and r['seed'] in SEEDS]
    summ['satcore'] = summarise(t4)
    ref = summ['satcore']['ring_mass']
    lean_ok = summ['lean']['ring_mass'] >= 0.75 * ref and summ['lean']['big4_overlap'] >= 3
    pc_ok = {n: bool(summ[n]['ring_mass'] >= 0.5 * ref and summ[n]['big4_overlap'] >= 3) for n in ('paircore_w3', 'paircore_w6')}
    out = dict(lean_holds=bool(lean_ok), paircore_restores=pc_ok, summary=summ, runs=res)
    with open(f'{OUT}/RC2.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps({k: v for k, v in out.items() if k != 'runs'}, indent=1, default=str))
