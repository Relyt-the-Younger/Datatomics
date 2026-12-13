"""L1 runner (results/L1_PREREGISTRATION.md): does a sun-and-sink light gradient give recurring molecules?
python -m datatomics.run_l1 RULE"""
import json
import math
import os
import sys
from collections import Counter
from multiprocessing import Pool

import numpy as np

from datatomics.triworld import TWorld
from datatomics.drive import run_driven, profile
from datatomics.rings import ring_census
from datatomics.graphcensus import triworld_graph, clusters, kind, topo_class, diversity, recurrence

OUT = 'results/l1'
L = 64
DENS = 0.05
SEEDS = range(6)
N_SUN, N_SINK = 0.3, 0.02
STEPS = 16                 # x 25k = 400k ticks, pooled over the last 4
POOL_FROM = 12
BANDS = 4                  # x bands from the sun (band 0 = hottest) to the sink


def census_banded(w):
    """WL kinds of clusters (3+) per x band by the cluster's mean distance from the sun column."""
    lab, ed = triworld_graph(w)
    L = w.L
    xs = []
    for arr in (w.UP, w.DN):
        for s in np.nonzero(arr)[0]:
            xs.append(int(s) % L)
    out = [Counter() for _ in range(BANDS)]
    mass = [Counter() for _ in range(BANDS)]
    allk = Counter(); coarse = Counter()
    ones = [((v - 1) & 1) + (((v - 1) >> 1) & 1) + (((v - 1) >> 2) & 1) for v in lab]
    for nodes, eidx in clusters(len(lab), ed):
        d = np.mean([min(xs[v], L - xs[v]) for v in nodes])        # 0 at sun, L/2 at sink
        b = min(BANDS - 1, int(d / (L / 2) * BANDS))
        mass[b][topo_class(len(nodes), len(eidx))] += len(nodes)
        if len(nodes) >= 3:
            k = kind(nodes, eidx, lab, ed)
            out[b][k] += 1; allk[k] += 1
            coarse[kind(nodes, eidx, ones, [(i, j, None) for i, j, _ in ed])] += 1
    return out, mass, allk, coarse


def run(args):
    rule, mode, seed, f0 = args
    w = TWorld(L, DENS, f0, seed, rule=rule)
    rng = np.random.default_rng(1000 + seed)
    rings = Counter(); rband = [0] * BANDS
    kinds = Counter(); ckinds = Counter(); band_k = [Counter() for _ in range(BANDS)]; band_m = [Counter() for _ in range(BANDS)]
    prof = []; flux = 0
    for k in range(STEPS):
        if mode == 'driven':
            qi, qo = run_driven(w, 25_000, N_SUN, N_SINK, rng)
            if k >= POOL_FROM:
                flux += qi
        else:
            w.run(25_000)
        if k >= POOL_FROM:
            for X, Y, comp, iso in ring_census(w)[0]:
                rings[str(comp)] += 1
                rband[min(BANDS - 1, int(min(X, L - X) / (L / 2) * BANDS))] += 1
            bk, bm, ak, ck = census_banded(w)
            kinds.update(ak); ckinds.update(ck)
            for b in range(BANDS):
                band_k[b].update(bk[b]); band_m[b].update(bm[b])
            prof.append(profile(w)[0].tolist())
    occ = np.mean(prof, axis=0)
    return dict(rule=rule, mode=mode, seed=seed, field0=f0, flux=flux, occ_profile=occ.tolist(),
                mean_occ=float(occ.mean()), kinds=dict(kinds.most_common(50)), n_kinds=len(kinds),
                coarse=dict(ckinds.most_common(50)), n_coarse=len(ckinds),
                rings=dict(rings), ring_band=rband, n_rings=sum(rings.values()),
                total=sum(kinds.values()), band_kinds=[dict(c.most_common(10)) for c in band_k],
                band_mass=[dict(m) for m in band_m], div=diversity(kinds, sum(band_m, Counter())))


def matched_field(rule):
    """Closed control at the driven worlds' mean field occupancy, measured in a pilot (seed 99)."""
    w = TWorld(L, DENS, 0.1, 99, rule=rule)
    rng = np.random.default_rng(99)
    run_driven(w, 200_000, N_SUN, N_SINK, rng)
    return float(profile(w)[0].mean())


if __name__ == '__main__':
    rule = sys.argv[1] if len(sys.argv) > 1 else 'edge'
    os.makedirs(OUT, exist_ok=True)
    nbar = matched_field(rule)
    print('matched field occupancy', nbar, flush=True)
    jobs = [(rule, m, s, nbar if m == 'closed' else 0.1) for m in ('driven', 'closed') for s in SEEDS]
    with Pool(4) as pool:
        res = pool.map(run, jobs, chunksize=1)
    D = [r for r in res if r['mode'] == 'driven']; C = [r for r in res if r['mode'] == 'closed']
    jd = recurrence([Counter(r['kinds']) for r in D]); jc = recurrence([Counter(r['kinds']) for r in C])
    cd = recurrence([Counter(r['coarse']) for r in D]); cc = recurrence([Counter(r['coarse']) for r in C])
    sun_j = recurrence([Counter(r['band_kinds'][0]) for r in D]); sink_j = recurrence([Counter(r['band_kinds'][-1]) for r in D])
    rd = recurrence([Counter(r['rings']) for r in D]); rc = recurrence([Counter(r['rings']) for r in C])
    # sorting: within-seed sun-vs-sink overlap against same-band overlap across seeds
    from itertools import combinations
    def jac(a, b):
        a, b = set(list(a)[:5]), set(list(b)[:5])
        return len(a & b) / len(a | b) if a | b else None
    within = [jac(r['band_kinds'][0], r['band_kinds'][-1]) for r in D]
    within = float(np.mean([x for x in within if x is not None])) if any(x is not None for x in within) else None
    out = dict(rule=rule, matched_occ=nbar, ring_recurrence_driven=rd, ring_recurrence_closed=rc,
               rings_driven=[r['n_rings'] for r in D], rings_closed=[r['n_rings'] for r in C],
               ring_band_driven=[r['ring_band'] for r in D], sun_vs_sink_within_seed=within, recurrence_driven=jd, recurrence_closed=jc,
               P1=bool(jd >= 0.3 and jd - jc >= 0.1), coarse_recurrence_driven=cd, coarse_recurrence_closed=cc,
               P1c=bool(cd >= 0.3 and cd - cc >= 0.1), sun_band_recurrence=sun_j, sink_band_recurrence=sink_j,
               n_kinds_driven=[r['n_kinds'] for r in D], n_kinds_closed=[r['n_kinds'] for r in C],
               eff_driven=[r['div']['eff_kinds'] for r in D], eff_closed=[r['div']['eff_kinds'] for r in C],
               runs=res)
    with open(f'{OUT}/L1_{rule}.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps({k: v for k, v in out.items() if k != 'runs'}, indent=1, default=str))
