"""Unified physics, stage U2: light charges loose matter, not tapes.

Kept from U1 (datatomics/unified.py): byte charge q = zeros - ones, charge binding
p = clip(1/2 - Qi*Qj/(2*Q0^2), 0, 1), bit conservation (so total charge is conserved), BFF
execution where each step costs one unit of work from the pair's stores, the thermal activation
loan (`act`, repaid from earnings, never leaves a cell richer), thermal noise.

Changed (U1 lesson: polarising tape bytes made the energy supply the same process as the damage):
* Each cell's loose bits (free 0s and free 1s) can be **hot** (charged) or cold. Light turns cold
  loose bits hot, at a per-epoch probability `rate(x)` per cold bit (symmetric gradient, peak in
  the middle column, zero at both edges). Light never touches a tape.
* Hot bits cool back to cold at probability `cool` per epoch (heat leaks away).
* Every bit a write flips draws one loose bit of the new value from the pool (and returns the old
  bit, cold). Drawn bits are taken hot first; each hot bit drawn releases `e_hot` units of work into
  the pair's store. So building tapes out of charged loose matter is what pays.
* Tape bytes no longer store energy themselves (U1 showed that pricing uphill writes makes copying
  unaffordable).
* Thermal-noise flips draw cold bits first; if they draw a hot bit its energy is lost as heat.
* Hot bits diffuse with the loose bits.
"""
import numpy as np
from numba import njit

from .physics import (TAPE, STRIP, MAX_STEPS, popcount8,
                      OP_H0_DEC, OP_H0_INC, OP_H1_DEC, OP_H1_INC, OP_DEC, OP_INC,
                      OP_COPY01, OP_COPY10, OP_LOOP, OP_END)
from .unified import tape_charge, bind_p, total_charge, total_ones


@njit(cache=True)
def write_h(strip, pos, new, pool, hot, store, e_hot):
    """pool = [free0, free1], hot = [hot0, hot1] (hot <= pool). Returns 1 if written."""
    old = np.int64(strip[pos])
    new = np.int64(new) & 0xFF
    if old == new:
        return 1
    up = popcount8(new & (~old & 0xFF))     # 0->1 flips draw free 1s, return free 0s
    down = popcount8(old & (~new & 0xFF))   # 1->0 flips draw free 0s, return free 1s
    net = up - down
    if net > 0 and pool[1] < net:
        return 0
    if net < 0 and pool[0] < -net:
        return 0
    # hot bits drawn (gross draws, before the returned bits come back)
    h1 = up if hot[1] >= up else hot[1]
    h0 = down if hot[0] >= down else hot[0]
    hot[1] -= h1
    hot[0] -= h0
    pool[1] -= net
    pool[0] += net
    # keep hot <= pool after the net change
    if hot[0] > pool[0]:
        hot[0] = pool[0]
    if hot[1] > pool[1]:
        hot[1] = pool[1]
    store[0] += e_hot * (h0 + h1)
    strip[pos] = new
    return 1


@njit(cache=True)
def run_strip_h(strip, pool, hot, store, cap, wmat, e_hot):
    n = strip.shape[0]
    h0 = np.int64(strip[0]) % n
    h1 = np.int64(strip[1]) % n
    ip = 2
    steps = 0
    while steps < MAX_STEPS and store[0] > 0:
        if ip < 0 or ip >= n:
            break
        store[0] -= 1
        c = strip[ip]
        wh = 0 if ip < TAPE else 1
        tgt = -1
        r = 0
        if c == OP_H0_DEC:
            h0 = (h0 - 1) % n
        elif c == OP_H0_INC:
            h0 = (h0 + 1) % n
        elif c == OP_H1_DEC:
            h1 = (h1 - 1) % n
        elif c == OP_H1_INC:
            h1 = (h1 + 1) % n
        elif c == OP_DEC:
            r = write_h(strip, h0, (np.int64(strip[h0]) - 1) & 0xFF, pool, hot, store, e_hot); tgt = h0
        elif c == OP_INC:
            r = write_h(strip, h0, (np.int64(strip[h0]) + 1) & 0xFF, pool, hot, store, e_hot); tgt = h0
        elif c == OP_COPY01:
            if strip[h1] != strip[h0]:
                r = write_h(strip, h1, strip[h0], pool, hot, store, e_hot); tgt = h1
        elif c == OP_COPY10:
            if strip[h0] != strip[h1]:
                r = write_h(strip, h0, strip[h1], pool, hot, store, e_hot); tgt = h0
        elif c == OP_LOOP:
            if strip[h0] == 0:
                depth = 1
                j = ip + 1
                while j < n and depth > 0:
                    if strip[j] == OP_LOOP:
                        depth += 1
                    elif strip[j] == OP_END:
                        depth -= 1
                    j += 1
                if depth != 0:
                    steps += 1
                    break
                ip = j - 1
        elif c == OP_END:
            if strip[h0] != 0:
                depth = 1
                j = ip - 1
                while j >= 0 and depth > 0:
                    if strip[j] == OP_END:
                        depth += 1
                    elif strip[j] == OP_LOOP:
                        depth -= 1
                    j -= 1
                if depth != 0:
                    steps += 1
                    break
                ip = j + 1
        if r == 1 and tgt >= 0:
            wmat[wh, 0 if tgt < TAPE else 1] += 1
            if store[0] > cap:
                store[0] = cap
        steps += 1
        ip += 1
    return steps


@njit(cache=True)
def seed_rng_h(seed):
    np.random.seed(seed)


@njit(cache=True)
def epoch_h(tapes, pool, hot, store, rate, W, H, radius, Q0, cap, act, e_hot, cool, execute,
            mut_rate, diff_frac, stats, mixed):
    """stats: pairs, steps, writes, heated, cooled, hot_drawn_by_noise(lost), bath, unused."""
    N = W * H
    # 1. light heats cold loose bits; hot bits cool
    for i in range(N):
        for b in range(2):
            if cool > 0.0 and hot[i, b] > 0:
                c = np.random.binomial(hot[i, b], cool)
                hot[i, b] -= c
                stats[4] += c
            r = rate[i]
            if r > 0.0:
                cold = pool[i, b] - hot[i, b]
                if cold > 0:
                    h = np.random.binomial(cold, r)
                    hot[i, b] += h
                    stats[3] += h
    Q = tape_charge(tapes)
    side = 2 * radius + 1
    offs = np.empty((side * side - 1, 2), np.int64)
    kk = 0
    for dy in range(-radius, radius + 1):
        for dx in range(-radius, radius + 1):
            if dx != 0 or dy != 0:
                offs[kk, 0] = dx
                offs[kk, 1] = dy
                kk += 1
    nnb = kk
    order = np.random.permutation(N)
    taken = np.zeros(N, np.bool_)
    nbperm = np.arange(nnb)
    strip = np.empty(STRIP, np.uint8)
    wmat = np.zeros((2, 2), np.int64)
    s = np.empty(1, np.int64)
    for oi in range(N):
        i = order[oi]
        if taken[i]:
            continue
        x = i % W
        y = i // W
        np.random.shuffle(nbperm)
        partner = -1
        for q in range(nnb):
            if mixed:
                j = np.random.randint(0, N)
                if j == i:
                    continue
            else:
                o = nbperm[q]
                j = ((y + offs[o, 1]) % H) * W + ((x + offs[o, 0]) % W)
            if taken[j]:
                continue
            if np.random.random() < bind_p(Q[i], Q[j], Q0):
                partner = j
                break
        if partner < 0:
            continue
        j = partner
        taken[i] = True
        taken[j] = True
        stats[0] += 1
        if not execute:
            continue
        s[0] = store[i] + store[j] + act
        strip[:TAPE] = tapes[i]
        strip[TAPE:] = tapes[j]
        wmat[:, :] = 0
        stats[1] += run_strip_h(strip, pool[i], hot[i], s, cap * 2, wmat, e_hot)
        stats[2] += wmat.sum()
        tapes[i] = strip[:TAPE]
        tapes[j] = strip[TAPE:]
        rem = s[0] - act
        if rem < 0:
            stats[6] += -rem
            rem = 0
        a = rem // 2
        b2 = rem - a
        stats[6] -= max(a - cap, 0) + max(b2 - cap, 0)
        store[i] = min(a, cap)
        store[j] = min(b2, cap)
    # 2. thermal noise: conserved bit flips, cold bits drawn first
    nbits = N * TAPE * 8
    nflip = np.random.binomial(nbits, mut_rate)
    for _ in range(nflip):
        bb = np.random.randint(0, nbits)
        cell = bb // (TAPE * 8)
        byte = (bb // 8) % TAPE
        bit = bb % 8
        old = np.int64(tapes[cell, byte])
        new = old ^ (1 << bit)
        t = 1 if new > old else 0      # the loose bit value drawn
        if pool[cell, t] > 0:
            if pool[cell, t] - hot[cell, t] <= 0:
                hot[cell, t] -= 1
                stats[5] += 1
            pool[cell, t] -= 1
            pool[cell, 1 - t] += 1
            tapes[cell, byte] = new
    # 3. diffusion of loose bits; hot bits travel with them
    if diff_frac > 0:
        share = np.empty((N, 2), np.int64)
        hshare = np.empty((N, 2), np.int64)
        for i in range(N):
            for t in range(2):
                sh = np.int64(pool[i, t] * diff_frac / 4.0)
                share[i, t] = sh
                # hot bits travel in proportion, adjusted so the sender keeps hot <= pool
                hh = sh * hot[i, t] // pool[i, t] if pool[i, t] > 0 else 0
                lo = sh - (pool[i, t] - hot[i, t]) // 4
                if hh < lo:
                    hh = lo
                if hh > sh:
                    hh = sh
                if hh < 0:
                    hh = 0
                hshare[i, t] = hh
        for i in range(N):
            x = i % W
            y = i // W
            nb0 = y * W + (x + 1) % W
            nb1 = y * W + (x - 1) % W
            nb2 = ((y + 1) % H) * W + x
            nb3 = ((y - 1) % H) * W + x
            for t in range(2):
                sh = share[i, t]
                hh = hshare[i, t]
                if sh == 0:
                    continue
                pool[i, t] -= 4 * sh
                hot[i, t] -= 4 * hh
                pool[nb0, t] += sh; pool[nb1, t] += sh; pool[nb2, t] += sh; pool[nb3, t] += sh
                hot[nb0, t] += hh; hot[nb1, t] += hh; hot[nb2, t] += hh; hot[nb3, t] += hh


class HWorld:
    def __init__(self, W=128, H=128, radius=2, Q0=32.0, rate=0.05, cool=0.01, e_hot=16,
                 cap=4096, act=128, execute=True, mut_rate=1.2e-4, diff_frac=0.10, pool0=64,
                 mixed=False, seed=0):
        self.params = dict(W=W, H=H, radius=radius, Q0=Q0, rate=rate, cool=cool, e_hot=e_hot,
                           cap=cap, act=act, execute=execute, mut_rate=mut_rate,
                           diff_frac=diff_frac, pool0=pool0, mixed=mixed, seed=seed,
                           physics='unified-U2')
        rng = np.random.default_rng(seed)
        self.W, self.H = W, H
        N = W * H
        self.tapes = rng.integers(0, 256, size=(N, TAPE), dtype=np.uint8)
        self.pool = np.full((N, 2), pool0, dtype=np.int64)
        self.hot = np.zeros((N, 2), dtype=np.int64)
        self.store = np.zeros(N, dtype=np.int64)
        xs = np.arange(N) % W
        half = (W - 1) / 2.0
        self.rate = rate * (1 - np.abs(xs - half) / half)
        self.cap = int(cap)
        seed_rng_h(np.int64(seed) + 1)
        self.stats = np.zeros(8, np.int64)
        self.epoch_n = 0

    def step(self):
        p = self.params
        self.stats[:] = 0
        epoch_h(self.tapes, self.pool, self.hot, self.store, self.rate, self.W, self.H,
                p['radius'], float(p['Q0']), self.cap, int(p['act']), int(p['e_hot']),
                float(p['cool']), p['execute'], p['mut_rate'], p['diff_frac'], self.stats,
                p['mixed'])
        self.epoch_n += 1
        return self.stats.copy()


@njit(cache=True)
def _sample_h(tapes, pool, hot, store, W, H, radius, Q0, cap, act, e_hot, mixed, n_inter, seed,
              out_old, out_new, out_cat, out_meta):
    """Milestone 3 detector sampler under U2 physics (see raf._sample)."""
    np.random.seed(seed)
    N = W * H
    Q = tape_charge(tapes)
    side = 2 * radius + 1
    offs = np.empty((side * side - 1, 2), np.int64)
    kk = 0
    for dy in range(-radius, radius + 1):
        for dx in range(-radius, radius + 1):
            if dx != 0 or dy != 0:
                offs[kk, 0] = dx
                offs[kk, 1] = dy
                kk += 1
    nnb = kk
    nbperm = np.arange(nnb)
    strip = np.empty(STRIP, np.uint8)
    p2 = np.empty(2, np.int64)
    h2 = np.empty(2, np.int64)
    s = np.empty(1, np.int64)
    wmat = np.zeros((2, 2), np.int64)
    E = 0
    ran = 0
    capE = out_old.shape[0]
    for _ in range(n_inter):
        i = np.random.randint(0, N)
        x = i % W
        y = i // W
        np.random.shuffle(nbperm)
        partner = -1
        for q in range(nnb):
            if mixed:
                j = np.random.randint(0, N)
                if j == i:
                    continue
            else:
                o = nbperm[q]
                j = ((y + offs[o, 1]) % H) * W + ((x + offs[o, 0]) % W)
            if np.random.random() < bind_p(Q[i], Q[j], Q0):
                partner = j
                break
        if partner < 0:
            continue
        j = partner
        ran += 1
        strip[:TAPE] = tapes[i]
        strip[TAPE:] = tapes[j]
        p2[0] = pool[i, 0]; p2[1] = pool[i, 1]
        h2[0] = hot[i, 0]; h2[1] = hot[i, 1]
        s[0] = store[i] + store[j] + act
        wmat[:, :] = 0
        run_strip_h(strip, p2, h2, s, cap * 2, wmat, e_hot)
        for half in range(2):
            cell = i if half == 0 else j
            other = j if half == 0 else i
            changed = False
            for t in range(TAPE):
                if strip[half * TAPE + t] != tapes[cell, t]:
                    changed = True
                    break
            if not changed or E >= capE:
                continue
            own = wmat[half, half]
            oth = wmat[1 - half, half]
            out_old[E] = tapes[cell]
            out_new[E] = strip[half * TAPE:(half + 1) * TAPE]
            if oth >= own:
                out_cat[E] = tapes[other]
                out_meta[E, 2] = 1
            else:
                out_cat[E] = tapes[cell]
                out_meta[E, 2] = 0
            out_meta[E, 0] = cell
            out_meta[E, 1] = own + oth
            E += 1
    return E, ran


def sample_events_h(world, n_inter=10000, seed=0):
    p = world.params
    cap = 2 * n_inter
    old = np.empty((cap, TAPE), np.uint8); new = np.empty((cap, TAPE), np.uint8)
    cat = np.empty((cap, TAPE), np.uint8); meta = np.zeros((cap, 3), np.int64)
    E, ran = _sample_h(world.tapes, world.pool, world.hot, world.store, world.W, world.H,
                       p['radius'], float(p['Q0']), world.cap, int(p['act']), int(p['e_hot']),
                       p['mixed'], n_inter, seed, old, new, cat, meta)
    return dict(old=old[:E], new=new[:E], cat=cat[:E], meta=meta[:E], ran=ran, n_inter=n_inter)
