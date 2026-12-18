"""T3 runner (results/T3_PREREGISTRATION.md): hexagon rings as the triangle world's atoms.
Edge-contact rule (default). python -m datatomics.run_t3"""
import json
import math
import os
from collections import Counter
from itertools import combinations
from multiprocessing import Pool

import numpy as np

from datatomics.triworld import TWorld
from datatomics.rings import ring_census, survival, ring_charge, expected_comp
from datatomics.run_t1 import shape, jacc

OUT = 'results/t3'
L = 64
DENS = (0.05, 0.1, 0.2)
FIELDS = (0.02, 0.1, 0.3)
SEEDS = range(4)
STEPS = 16          # x 25k = 400k ticks; outcomes pooled over the last 4 censuses
POOL_FROM = 12


def has_hex(key):
    pos = {(x, y, o) for x, y, o, v in key}
    for (X, Y, o) in pos:
        if o == 0 and {(X - 1, Y, 1), (X - 1, Y, 0), (X - 1, Y - 1, 1), (X, Y - 1, 0), (X, Y - 1, 1)} <= pos:
            return True
    return False


def temperature(n):
    return 1 / math.log((1 - n) / n)


def rewind(seed):
    w = TWorld(L, 0.1, 0.1, seed)
    s = w.snapshot(); e0 = w.energy(); k0 = w.kinds(); drift = []
    for i in range(50):
        w.run(1000)
        if w.energy() != e0 or w.kinds() != k0:
            drift.append(w.t)
    w.rewind(50_000)
    return dict(seed=seed, exact=bool(w.same(s)), drift=drift[:5])


def run(args):
    dens, f0, seed = args[:3]
    rule = args[3] if len(args) > 3 else 'edge'
    prm = tuple(args[4]) if len(args) > 4 else (0, 0, 0, 0)
    w = TWorld(L, dens, f0, seed, rule=rule, prm=prm)
    traj = []; comps = Counter(); isos = Counter(); qs = Counter(); surv = []
    mass = Counter(); shapes = Counter(); six = 0; six_ring = 0; sheet = []
    for k in range(STEPS):
        if k >= POOL_FROM:
            w.run(24_000)
            r0, _, _ = ring_census(w)
            w.run(1000)
            r1, _, _ = ring_census(w)
            sv = survival(r0, r1, L)
            if sv is not None:
                surv.append((sv, len(r0)))
        else:
            w.run(25_000)
        rings, nfull, sh = ring_census(w)
        n = w.quanta() / (4 * L * L)
        traj.append(dict(t=w.t, U=w.U(), n=n, rings=len(rings), hexes=nfull, sheet=sh))
        if k >= POOL_FROM:
            sheet.append(sh)
            for X, Y, comp, iso in rings:
                comps[comp] += 1; isos[iso] += 1; qs[ring_charge(comp)] += 1
            for key, s in w.clusters():
                if s < 3:
                    mass['small'] += s
                    continue
                if s == 6 and len(key) == 6 and has_hex(key):
                    mass['ring'] += s; six += 1; six_ring += 1
                elif has_hex(key):
                    mass['sheet'] += s
                else:
                    mass['open'] += s
                if s == 6 and not has_hex(key):
                    six += 1
                if s <= 12:
                    shapes[shape(key)] += 1
    kinds = w.kinds()
    exp = expected_comp(kinds)
    nr = sum(comps.values())
    enr = {str(c): dict(obs=o, exp=exp[c] * nr, ratio=o / (exp[c] * nr) if exp[c] else None)
           for c, o in comps.items()}
    neutral_exp = sum(p for c, p in exp.items() if ring_charge(c) == 0)
    tot = sum(shapes.values())
    H = -sum(c / tot * math.log(c / tot) for c in shapes.values()) if tot else 0.0
    sv_w = sum(a * b for a, b in surv) / max(1, sum(b for a, b in surv)) if surv else None
    return dict(density=dens, field0=f0, seed=seed, rule=rule, prm=list(prm), n_end=traj[-1]['n'], T_end=temperature(traj[-1]['n']),
                traj=traj, n_rings=nr, ring_share6=six_ring / six if six else None, n_six=six,
                survival=sv_w, n_surv=sum(b for a, b in surv), comps=[[list(c), o] for c, o in comps.most_common()],
                top5=[list(c) for c, o in comps.most_common(5)], isomers=len(isos), enrichment=enr,
                neutral_obs=qs[0] / nr if nr else None, neutral_exp=neutral_exp,
                ring_charge=sorted(qs.items()), mass=dict(mass), sheet=float(np.mean(sheet)),
                shapes_eff=math.exp(H), kinds=kinds)


def spearman(x, y):
    from scipy.stats import spearmanr
    r = spearmanr(x, y)
    return float(r.correlation), float(r.pvalue)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    with Pool(4) as pool:
        rw = pool.map(rewind, range(3))
        print('rewinds', rw, flush=True)
        jobs = [(d, f, s) for d in DENS for f in FIELDS for s in SEEDS]
        jobs.sort(key=lambda j: -j[0])
        res = pool.map(run, jobs, chunksize=1)
    rw_ok = all(r['exact'] and not r['drift'] for r in rw)
    conds = {}
    for d in DENS:
        for f in FIELDS:
            R = sorted([r for r in res if r['density'] == d and r['field0'] == f], key=lambda r: r['seed'])
            m = Counter()
            for r in R:
                m.update(r['mass'])
            tm = sum(m.values())
            cls = {k: v / tm for k, v in m.items()}
            nsix = sum(r['n_six'] for r in R)
            rs = [r['ring_share6'] for r in R if r['ring_share6'] is not None]
            # per-seed enriched compositions (>= 2x expectation, >= 3 observed)
            enr_sets = [set(c for c, e in r['enrichment'].items() if e['ratio'] and e['ratio'] >= 2 and e['obs'] >= 3)
                        for r in R]
            enr_all = Counter(c for s in enr_sets for c in s)
            conds[f'{d}_{f}'] = dict(
                T_end=[r['T_end'] for r in R], n_rings=[r['n_rings'] for r in R], n_six=nsix,
                ring_share6=rs, ring_share6_pooled=sum((r['ring_share6'] or 0) * r['n_six'] for r in R) / nsix if nsix else None,
                survival=[r['survival'] for r in R], n_surv=[r['n_surv'] for r in R],
                top5_jaccard=jacc([set(map(tuple, r['top5'])) for r in R if r['n_rings'] >= 10]),
                enriched_3of4=[c for c, n in enr_all.items() if n >= 3],
                neutral_obs=[r['neutral_obs'] for r in R], neutral_exp=[r['neutral_exp'] for r in R],
                mass_classes=cls, dominant=max(cls, key=cls.get) if cls else None,
                shapes_eff=[r['shapes_eff'] for r in R], sheet=[r['sheet'] for r in R])
    # outcomes
    cold = [c for c in conds.values() if c['n_six'] >= 20]
    R1 = None
    coldest = min(conds.items(), key=lambda kv: np.mean(kv[1]['T_end']))
    sv_pts = [(np.mean(c['T_end']), np.mean([s for s in c['survival'] if s is not None]))
              for c in conds.values() if sum(c['n_surv']) >= 20]
    rho, p = spearman([a for a, b in sv_pts], [b for a, b in sv_pts]) if len(sv_pts) >= 4 else (None, None)
    R1 = bool(coldest[1]['ring_share6_pooled'] is not None and coldest[1]['ring_share6_pooled'] >= 0.5
              and coldest[1]['n_six'] >= 20)
    cs = [s for s in coldest[1]['survival'] if s is not None]
    R2 = bool(rho is not None and rho < 0 and p < 0.05 and cs and np.mean(cs) >= 0.5)
    R3 = bool(any(c['enriched_3of4'] for c in conds.values()))
    neu = [(o, e) for c in conds.values() for o, e in zip(c['neutral_obs'], c['neutral_exp']) if o is not None]
    R3b = bool(sum(o > e for o, e in neu) >= 0.75 * len(neu)) if neu else False
    R4 = bool(any(c['top5_jaccard'] >= 0.3 for c in conds.values()))
    doms = [c['dominant'] for c in conds.values()]
    D_warn = len(set(doms)) == 1
    out = dict(rewind_ok=rw_ok, R1_rings_are_the_unit=R1, R2_stability=R2, survival_spearman=[rho, p],
               coldest=coldest[0], R3_enriched_elements=R3, R3b_neutral_enriched=R3b, R4_recurring=R4,
               dominant_classes=doms, diversity_warning=D_warn, conditions=conds, rewinds=rw, runs=res)
    with open(f'{OUT}/T3.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps({k: v for k, v in out.items() if k not in ('runs', 'rewinds', 'conditions')}, indent=1, default=str))
