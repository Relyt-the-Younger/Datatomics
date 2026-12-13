"""T3x (exploratory, not pre-registered): replay T3's worlds (same seeds, deterministic) and count how
many distinct ring kinds exist and survive, at three levels: coarse (centre charge, rim charge),
element (sorted ones-counts), fine (raw 18-bit configuration, no symmetry reduction).
python -m datatomics.run_t3x"""
import json
import os
from collections import Counter, defaultdict
from multiprocessing import Pool

from datatomics.triworld import TWorld
from datatomics.rings import ring_detail, survival_by
from datatomics.run_t3 import L, DENS, FIELDS, SEEDS, STEPS, POOL_FROM

OUT = 'results/t3'
LEVELS = ('coarse', 'comp', 'raw')


def run(args):
    dens, f0, seed = args
    w = TWorld(L, dens, f0, seed)
    seen = {lv: Counter() for lv in LEVELS}
    surv = {lv: defaultdict(lambda: [0, 0]) for lv in LEVELS}
    for k in range(STEPS):
        if k >= POOL_FROM:
            w.run(24_000)
            r0 = ring_detail(w)
            w.run(1000)
            r1 = ring_detail(w)
            for lv in LEVELS:
                for r, ok in zip(r0, survival_by(r0, r1, L, lv)):
                    s = surv[lv][str(r[lv])]
                    s[0] += ok; s[1] += 1
            for lv in LEVELS:
                for r in r1:
                    seen[lv][str(r[lv])] += 1
        else:
            w.run(25_000)
    return dict(density=dens, field0=f0, seed=seed,
                seen={lv: dict(seen[lv]) for lv in LEVELS},
                surv={lv: {k: v for k, v in surv[lv].items()} for lv in LEVELS})


if __name__ == '__main__':
    jobs = sorted([(d, f, s) for d in DENS for f in FIELDS for s in SEEDS], key=lambda j: -j[0])
    with Pool(4) as pool:
        res = pool.map(run, jobs, chunksize=1)
    summ = {}
    for lv in LEVELS:
        seen = Counter(); sv = defaultdict(lambda: [0, 0])
        for r in res:
            seen.update(r['seen'][lv])
            for k, (a, b) in r['surv'][lv].items():
                sv[k][0] += a; sv[k][1] += b
        survivors = [k for k, (a, b) in sv.items() if a > 0]
        stable = [k for k, (a, b) in sv.items() if b >= 3 and a / b >= 0.5]
        summ[lv] = dict(distinct_seen=len(seen), distinct_survived_once=len(survivors),
                        distinct_stable=len(stable), total_rings=sum(seen.values()),
                        top=[[k, c, sv[k]] for k, c in seen.most_common(15)])
    out = dict(summary=summ, runs=res)
    with open(f'{OUT}/T3x.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    print(json.dumps(summ, indent=1, default=str))
