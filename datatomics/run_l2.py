"""L2 runner (results/L2_PREREGISTRATION.md): pulsing sun. python -m datatomics.run_l2"""
import json
import os
from collections import Counter
from multiprocessing import Pool

import numpy as np

from datatomics.triworld import TWorld
from datatomics.drive import redraw, profile
from datatomics.graphcensus import recurrence
from datatomics.rings import ring_census
from datatomics.run_l1 import census_banded, L, DENS, SEEDS, BANDS, N_SINK, STEPS, POOL_FROM

OUT = 'results/l2'
RULE = 'satcore'
DAY, NIGHT = 0.3, 0.02
PERIODS = (50_000, 100_000)


def step(w, n, mode, period, rng):
    """Advance n ticks. mode 'pulsed': sun column at DAY for the first half of each period, NIGHT for the
    second; sink fixed at N_SINK. mode 'closed': no reservoirs."""
    if mode == 'closed':
        w.run(n)
        return
    for _ in range(n):
        w.run(1)
        day = (w.t % period) < period // 2
        redraw(w.F, L, 0, DAY if day else NIGHT, rng)
        redraw(w.F, L, L // 2, N_SINK, rng)


def run(args):
    mode, period, seed, f0 = args
    w = TWorld(L, DENS, f0, seed, rule=RULE)
    rng = np.random.default_rng(2000 + seed)
    kinds = Counter(); ckinds = Counter(); rings = Counter(); rband = [0] * BANDS
    band_m = [Counter() for _ in range(BANDS)]; occs = []; traj = []
    for k in range(STEPS):
        step(w, 25_000, mode, period, rng)
        occ = float(profile(w)[0].mean()); traj.append(occ)
        if k >= POOL_FROM:
            occs.append(occ)
            for X, Y, comp, iso in ring_census(w)[0]:
                rings[str(comp)] += 1
                rband[min(BANDS - 1, int(min(X, L - X) / (L / 2) * BANDS))] += 1
            bk, bm, ak, ck = census_banded(w)
            kinds.update(ak); ckinds.update(ck)
            for b in range(BANDS):
                band_m[b].update(bm[b])
    tm = sum(band_m, Counter()); t = sum(tm.values())
    return dict(mode=mode, period=period, seed=seed, field0=f0, occ_traj=traj, mean_occ=float(np.mean(occs)),
                kinds=dict(kinds.most_common(50)), coarse=dict(ckinds.most_common(50)), n_kinds=len(kinds),
                n_coarse=len(ckinds), rings=dict(rings), n_rings=sum(rings.values()), ring_band=rband,
                mass={k: v / t for k, v in tm.items()})


def pilot(args):
    kind, x = args
    if kind == 'pulsed':
        w = TWorld(L, DENS, 0.1, 99, rule=RULE)
        rng = np.random.default_rng(99)
        occ = []
        for k in range(8):
            step(w, 25_000, 'pulsed', x, rng)
            if k >= 4:
                occ.append(float(profile(w)[0].mean()))
        return ('pulsed', x, float(np.mean(occ)))
    w = TWorld(L, DENS, x, 99, rule=RULE)
    w.run(200_000)
    return ('closed', x, float(profile(w)[0].mean()))


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    with Pool(4) as pool:
        pil = pool.map(pilot, [('pulsed', p) for p in PERIODS] + [('closed', s) for s in (0.02, 0.05, 0.08)],
                       chunksize=1)
        print('pilots', pil, flush=True)
        target = float(np.mean([o for k, x, o in pil if k == 'pulsed']))
        cl = sorted((x, o) for k, x, o in pil if k == 'closed')
        f0c = float(np.interp(target, [o for x, o in cl], [x for x, o in cl]))
        print('target end occupancy', target, 'closed start field', f0c, flush=True)
        jobs = [('pulsed', p, s, 0.1) for p in PERIODS for s in SEEDS] + [('closed', 0, s, f0c) for s in SEEDS]
        res = pool.map(run, jobs, chunksize=1)
    l1 = [r for r in json.load(open('results/l1/L1_satcore.json'))['runs'] if r['mode'] == 'driven']
    arms = {f'pulsed_{p}': [r for r in res if r['mode'] == 'pulsed' and r['period'] == p] for p in PERIODS}
    arms['closed_matched'] = [r for r in res if r['mode'] == 'closed']
    arms['steady_L1'] = l1
    summ = {}
    for a, R in arms.items():
        summ[a] = dict(recurrence=recurrence([Counter(r['kinds']) for r in R]),
                       coarse_recurrence=recurrence([Counter(r['coarse']) for r in R]),
                       ring_recurrence=recurrence([Counter(r['rings']) for r in R]),
                       mean_occ=[round(r['mean_occ'], 3) for r in R], n_rings=[r['n_rings'] for r in R],
                       n_coarse=[r['n_coarse'] for r in R])
    c = summ['closed_matched']
    P1 = {p: bool(summ[p]['recurrence'] >= 0.3 and summ[p]['recurrence'] - c['recurrence'] >= 0.1) for p in summ if p.startswith('pulsed')}
    P1c = {p: bool(summ[p]['coarse_recurrence'] >= 0.3 and summ[p]['coarse_recurrence'] - c['coarse_recurrence'] >= 0.1) for p in P1}
    occ_ok = abs(np.mean([r['mean_occ'] for r in arms['closed_matched']]) - target) <= 0.02
    out = dict(target_occ=target, closed_start=f0c, pilots=pil, heat_matched=bool(occ_ok), P1=P1, P1c=P1c,
               summary=summ, runs=res)
    with open(f'{OUT}/L2.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps({k: v for k, v in out.items() if k != 'runs'}, indent=1, default=str))
