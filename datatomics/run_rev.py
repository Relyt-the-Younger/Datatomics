"""Runner for R0-R2 (results/R0-2_PREREGISTRATION.md). Usage: python -m datatomics.run_rev [r0|r1|r2|all]"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

from functools import partial
from datatomics.revworld import World as _World

World = partial(_World, scatter=False)   # R0-R2 were run before scatter became the default

OUT = 'results/r'


def save(name, obj):
    os.makedirs(OUT, exist_ok=True)
    with open(f'{OUT}/{name}.json', 'w') as f:
        json.dump(obj, f, indent=1)
    print(name, json.dumps(obj)[:400], flush=True)


# ------------------------------------------------------------ helpers

def rewind_job(args):
    L, md, fd, seed, n, move, check_every = args
    w = World(L, md, fd, seed, move_matter=move)
    s = w.snapshot()
    ch0 = [int(((w.F >> c) & 1).sum()) for c in range(4)]
    p0 = w.momentum(); q0 = w.quanta(); c0 = w.charge()
    drift = []
    t0 = time.time()
    done = 0
    while done < n:
        k = min(check_every, n - done)
        w.run(k); done += k
        ch = [int(((w.F >> c) & 1).sum()) for c in range(4)]
        if md == 0 and (ch != ch0 or w.momentum() != p0):
            drift.append(done)
        if w.quanta() != q0 or w.charge() != c0:
            drift.append(done)
    w.rewind(n)
    return dict(L=L, matter=md, field=fd, seed=seed, ticks=n, move=move, exact=bool(w.same(s)),
                drift_ticks=drift[:10], moves=int(w.stats[0]), secs=round(time.time() - t0, 1))


def blob_world(L, md, seed, blob=16, dens=0.5):
    w = World(L, md, 0.0, seed, move_matter=False)
    rng = np.random.default_rng(seed + 1000)
    c = L // 2
    for y in range(c - blob // 2, c + blob // 2):
        for x in range(c - blob // 2, c + blob // 2):
            for ch in range(4):
                if rng.random() < dens:
                    w.F[y * L + x] |= (1 << ch)
    return w


def spread(w):
    L = w.L
    n = np.zeros(L * L)
    for ch in range(4):
        n += (w.F >> ch) & 1
    ys, xs = np.divmod(np.arange(L * L), L)
    dx = xs - L // 2 + 0.5; dy = ys - L // 2 + 0.5
    tot = n.sum()
    return float(((dx ** 2 + dy ** 2) * n).sum() / tot / 2)   # per-axis variance


def fit_alpha(ts, vs, v0):
    ex = np.array(vs) - v0
    ok = ex > 0
    a, _ = np.polyfit(np.log(np.array(ts)[ok]), np.log(ex[ok]), 1)
    return float(a)


def blob_alpha(L, md, seed, ts):
    w = blob_world(L, md, seed)
    v0 = spread(w)
    vs = []
    for t in ts:
        w.run(t - w.t)
        vs.append(spread(w))
    return dict(alpha=fit_alpha(ts, vs, v0), var0=v0, ts=ts, var=vs)


# ------------------------------------------------------------ stages

def r0(pool):
    jobs = [(64, 0.0, 0.25, s, 1_000_000, False, 100_000) for s in range(3)]
    jobs += [(256, 0.0, 0.25, s, 20_000, False, 1_000) for s in range(3)]
    rw = pool.map(rewind_job, jobs)
    ts = [8, 12, 16, 24, 32, 40, 48]
    bal = [blob_alpha(256, 0.0, s, ts) for s in range(3)]
    al = [b['alpha'] for b in bal]
    kill = (not all(r['exact'] for r in rw)) or any(r['drift_ticks'] for r in rw) or min(al) < 1.5
    save('R0', dict(rewinds=rw, ballistic=bal, alpha_vacuum=al, kill=bool(kill)))


def shadow(seed):
    L = 256
    w = World(L, 0.0, 0.0, seed, move_matter=False)
    rng = np.random.default_rng(seed + 2000)
    for y in range(32, 96, 2):          # 64 x 64 packet centred (64, 64), TL corners of p = 0
        for x in range(32, 96, 2):
            if rng.random() < 0.5:
                w.F[y * L + x] |= 1
    for y in range(120, 136):           # 16 x 16 obstacle centred (128, 128)
        for x in range(120, 136):
            w.O[y * L + x] = 1
    def box(cx, cy):
        n = 0
        for y in range(cy - 8, cy + 8):
            for x in range(cx - 8, cx + 8):
                n += int(w.F[y * L + x] & 1)
        return n
    sh = 0; ct = 0
    w.run(100)
    for _ in range(100, 125):
        sh += box(176, 176); ct += box(192, 160)
        w.run(1)
    return dict(seed=seed, shadow=sh, control=ct, ratio=sh / ct if ct else None)


def r1(pool):
    rw = pool.map(rewind_job, [(256, 0.3, 0.25, s, 20_000, False, 1_000) for s in range(3)])
    ts = [64, 96, 128, 192, 256, 384, 512, 768, 1024]
    mat = [blob_alpha(256, 0.3, s, ts) for s in range(3)]
    vac = [blob_alpha(256, 0.0, s, [8, 12, 16, 24, 32, 40, 48]) for s in range(3)]
    sh = [shadow(s) for s in range(3)]
    am = [m['alpha'] for m in mat]; av = [v['alpha'] for v in vac]
    ratios = [s['ratio'] for s in sh]
    kill = ((not all(r['exact'] for r in rw)) or max(am) > 1.5 or min(av) < 1.5 or
            any(r is not None and r >= 0.5 for r in ratios))
    save('R1', dict(rewinds=rw, alpha_matter=am, alpha_vacuum=av, matter_runs=mat, shadow=sh,
                    kill=bool(kill)))


def mobility(args):
    L, fd, seed, n = args
    w = World(L, 0.3, fd, seed)
    ids = w.ID[w.O == 1]
    def pos():
        idx = np.full(L * L, -1, np.int64)
        occ = np.nonzero(w.O)[0]
        idx[w.ID[occ]] = occ
        p = idx[ids]
        return p % L, p // L
    x0, y0 = pos()
    ux = np.zeros(len(ids)); uy = np.zeros(len(ids))
    px, py = x0, y0
    ts = []; msd = []
    for k in range(n // 32):
        w.run(32)
        x, y = pos()
        dx = (x - px + L // 2) % L - L // 2; dy = (y - py + L // 2) % L - L // 2
        ux += dx; uy += dy; px, py = x, y
        ts.append(w.t); msd.append(float((ux ** 2 + uy ** 2).mean()))
    return dict(field=fd, seed=seed, ts=ts, msd=msd, moves=int(w.stats[0]))


def entropy(w, P=8):
    L = w.L
    n = np.zeros(L * L)
    for ch in range(4):
        n += (w.F >> ch) & 1
    g = n.reshape(L // P, P, L // P, P).sum(axis=(1, 3)) / (4 * P * P)
    h = np.zeros_like(g)
    m = (g > 0) & (g < 1)
    h[m] = -(g[m] * np.log2(g[m]) + (1 - g[m]) * np.log2(1 - g[m]))
    return float(h.sum() * 4 * P * P)


def second_law(seed):
    L = 128
    w = World(L, 0.3, 0.0, seed)
    rng = np.random.default_rng(seed + 3000)
    for s in range(L * L):
        if s % L < L // 2:
            for ch in range(4):
                if rng.random() < 0.5:
                    w.F[s] |= (1 << ch)
    snap = w.snapshot()
    def left_share():
        n = np.zeros(L * L)
        for ch in range(4):
            n += (w.F >> ch) & 1
        n = n.reshape(L, L)
        return float(n[:, :L // 2].sum() / n.sum())
    f = w.quanta() / (4 * L * L)
    smax = -(f * np.log2(f) + (1 - f) * np.log2(1 - f)) * 4 * L * L
    S = [entropy(w)]; ts = [0]; share = [left_share()]
    for k in range(80):
        w.run(50); S.append(entropy(w)); ts.append(w.t); share.append(left_share())
    # fragile rewind: flip one field bit in the middle of the world
    mid = (L // 2) * L + L // 2
    w.F[mid] ^= 1
    w.rewind(4000)
    diff = float((w.F != snap[2]).mean())
    fr_share = left_share()
    return dict(seed=seed, ts=ts, S=S, Smax=smax, left_share=share, fragile_diff_cells=diff,
                fragile_left_share=fr_share)


def r2(pool):
    rw = pool.map(rewind_job, [(256, 0.3, 0.25, s, 20_000, True, 1_000) for s in range(3)])
    frozen = []
    for s in range(3):
        w = World(128, 0.3, 0.0, s); snap = w.snapshot(); w.run(5000)
        frozen.append(dict(seed=s, moves=int(w.stats[0]), unchanged=bool(w.same((snap[0], snap[1], snap[2], snap[3], w.t)))))
    dens = [0.02, 0.05, 0.1, 0.2, 0.4]
    mob = pool.map(mobility, [(128, d, s, 4000) for d in dens for s in range(3)])
    means = [float(np.mean([m['msd'][-1] for m in mob if m['field'] == d])) for d in dens]
    a02 = []
    for m in mob:
        if m['field'] == 0.2:
            a, _ = np.polyfit(np.log(m['ts']), np.log(m['msd']), 1); a02.append(float(a))
    sl = pool.map(second_law, range(3))
    sl_pass = []
    for r in sl:
        S0 = r['S'][0]; gap = r['Smax'] - S0
        sl_pass.append(bool(r['S'][-1] >= S0 + 0.5 * gap))
    kill = ((not all(r['exact'] for r in rw)) or any(f['moves'] > 0 for f in frozen) or
            any(means[i + 1] <= means[i] for i in range(len(means) - 1)) or not all(sl_pass) or
            any(r['fragile_left_share'] > 0.9 for r in sl))
    for m in mob:   # keep files small
        m['ts'] = m['ts'][::5]; m['msd'] = m['msd'][::5]
    save('R2', dict(rewinds=rw, frozen=frozen, mobility_final_msd=dict(zip(map(str, dens), means)),
                    msd_alpha_at_0_2=a02, mobility_runs=mob, second_law=sl,
                    second_law_pass=sl_pass, kill=bool(kill)))


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    with Pool(4) as pool:
        if which in ('r0', 'all'):
            r0(pool)
        if which in ('r1', 'all'):
            r1(pool)
        if which in ('r2', 'all'):
            r2(pool)
