"""Unified physics (Datatomics 2, stage U1): one number per byte gives both binding and energy.

Datatom = byte. Its **charge** is q(b) = zeros - ones = 8 - 2*popcount(b), in -8..+8.
Its **energy** is its distance from neutral, |q(b)|. A tape's charge Q is the sum over its bytes.

Everything else is kept from the core substrate: the BFF instruction set, 64-byte tapes paired
into 128-byte strips, a 2D torus, per-cell free pools of 0 and 1 bits, bit conservation (so
total charge, tapes plus pools, is conserved exactly), and thermal noise (conserved bit flips).

What changes:

* Binding by charge. A candidate partner j of tape i is accepted with probability
      p = clip(1/2 - Q_i * Q_j / (2 * Q0^2), 0, 1)
  Neutral pairs bind half the time, opposite charges attract (up to certain binding),
  like charges repel. Q0 is the screening scale: small Q0 = strongly selective, large Q0 =
  everything binds half the time.
* No energy tokens from outside. Energy lives in the bytes. Each cell has a store of free
  work (capped), counted in steps. An executed step costs 1. One unit of |q| is worth k steps
  of work (k is the exchange rate between byte energy and computation, default 8). A write that moves a byte towards neutral
  releases the drop in |q| into the store; a write that moves it away from neutral must be
  paid from the store, or it fails. The two tapes of a pair share their two stores.
  (Instructions are near neutral, |q| <= 4, so writing code over charged bytes pays.)
* Activation from the heat bath. Every bound pair may borrow `act` units of work for its run
  (thermal activation, like the energy that lets a chemical reaction start). The loan is
  repaid out of what the run earns; whatever cannot be repaid is lost to the bath. So the bath
  can start a run but can never leave a cell richer. `act` is the temperature-like knob; the
  net amount the bath paid is tallied so the energy ledger closes.
* The gradient is a flux of polarisation, like light: each epoch, in each cell, each byte is
  polarised with probability rate(x) (symmetric gradient, highest in the middle column,
  zero at both edges). Polarising sets the byte to 0x00 or 0xFF (|q| = 8), paying the bits
  out of the local pool, so matter and charge stay conserved; only energy enters.
"""
import numpy as np
from numba import njit

from .physics import (TAPE, STRIP, MAX_STEPS, popcount8,
                      OP_H0_DEC, OP_H0_INC, OP_H1_DEC, OP_H1_INC, OP_DEC, OP_INC,
                      OP_COPY01, OP_COPY10, OP_LOOP, OP_END)


@njit(cache=True, inline='always')
def charge(b):
    return 8 - 2 * popcount8(np.int64(b))


@njit(cache=True, inline='always')
def benergy(b):
    return abs(8 - 2 * popcount8(np.int64(b)))


@njit(cache=True)
def write_u(strip, pos, new, pool, store, k=1):
    """Write under unified physics. pool = [free0, free1]; store = int64[1] work available.
    Bits must be paid from the pool; any rise in |q| must be paid from the store; any fall in
    |q| is added to the store. Returns 1 if written, 0 if it failed (byte unchanged)."""
    old = np.int64(strip[pos])
    new = np.int64(new) & 0xFF
    if old == new:
        return 1
    up = popcount8(new & (~old & 0xFF))
    down = popcount8(old & (~new & 0xFF))
    net = up - down
    if net > 0 and pool[1] < net:
        return 0
    if net < 0 and pool[0] < -net:
        return 0
    dE = k * (benergy(new) - benergy(old))
    if dE > 0 and store[0] < dE:
        return 0
    pool[1] -= net
    pool[0] += net
    store[0] -= dE
    strip[pos] = new
    return 1


@njit(cache=True)
def run_strip_u(strip, pool, store, cap, wmat, k=1):
    """BFF execution (as physics.run_strip) under unified physics. Each step costs 1 unit from
    store; execution stops when the store is empty or MAX_STEPS is reached. The store is
    capped at `cap` after every write. Successful writes are tallied in wmat[writer, target].
    Returns steps."""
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
            r = write_u(strip, h0, (np.int64(strip[h0]) - 1) & 0xFF, pool, store, k); tgt = h0
        elif c == OP_INC:
            r = write_u(strip, h0, (np.int64(strip[h0]) + 1) & 0xFF, pool, store, k); tgt = h0
        elif c == OP_COPY01:
            if strip[h1] != strip[h0]:
                r = write_u(strip, h1, strip[h0], pool, store, k); tgt = h1
        elif c == OP_COPY10:
            if strip[h0] != strip[h1]:
                r = write_u(strip, h0, strip[h1], pool, store, k); tgt = h0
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
def tape_charge(tapes):
    out = np.zeros(tapes.shape[0], np.int64)
    for i in range(tapes.shape[0]):
        s = 0
        for t in range(TAPE):
            s += 8 - 2 * popcount8(np.int64(tapes[i, t]))
        out[i] = s
    return out


@njit(cache=True, inline='always')
def bind_p(Qi, Qj, Q0):
    p = 0.5 - (Qi * Qj) / (2.0 * Q0 * Q0)
    if p < 0.0:
        return 0.0
    if p > 1.0:
        return 1.0
    return p


@njit(cache=True)
def seed_rng_u(seed):
    np.random.seed(seed)


@njit(cache=True)
def _pair_and_run(tapes, pool, store, Q, i, j, cap, act, wmat, strip, execute, bath, k):
    """Run the pair (i, j) in place. Budget = store[i] + store[j] + act (the loan from the
    bath). Afterwards the loan is repaid as far as possible and the rest split evenly.
    bath[0] accumulates the net work the bath paid (unrepaid loans)."""
    tot = store[i] + store[j]
    s = np.empty(1, np.int64)
    s[0] = tot + act
    if not execute or s[0] <= 0:
        return 0
    strip[:TAPE] = tapes[i]
    strip[TAPE:] = tapes[j]
    steps = run_strip_u(strip, pool[i], s, cap * 2, wmat, k)
    tapes[i] = strip[:TAPE]
    tapes[j] = strip[TAPE:]
    rem = s[0] - act
    if rem < 0:
        bath[0] += -rem
        rem = 0
    a = rem // 2
    b = rem - a
    # any excess above the caps is lost as heat (tallied as negative bath payment)
    bath[0] -= max(a - cap, 0) + max(b - cap, 0)
    store[i] = min(a, cap)
    store[j] = min(b, cap)
    return steps


@njit(cache=True)
def epoch_u(tapes, pool, store, rate, W, H, radius, Q0, cap, act, execute, mut_rate,
            diff_frac, stats, mixed=False, kwork=8):
    """One epoch of unified physics, in place.
    stats (int64[8]): pairs, steps, writes(ok, from wmat), polarised, polarise_failed,
    mut_ok, mut_failed, bath (net work paid by the heat bath)."""
    bath = np.zeros(1, np.int64)
    N = W * H
    # 1. polarisation flux (energy in, matter and charge conserved via the pool)
    for i in range(N):
        r = rate[i]
        if r <= 0.0:
            continue
        k = np.random.binomial(TAPE, r)
        for _ in range(k):
            t = np.random.randint(0, TAPE)
            old = np.int64(tapes[i, t])
            ones = popcount8(old)
            if np.random.random() < 0.5:
                # to 0x00: release `ones` 1-bits to the pool, take as many 0s
                if pool[i, 0] >= ones:
                    pool[i, 0] -= ones
                    pool[i, 1] += ones
                    tapes[i, t] = 0
                    stats[3] += 1
                else:
                    stats[4] += 1
            else:
                zeros = 8 - ones
                if pool[i, 1] >= zeros:
                    pool[i, 1] -= zeros
                    pool[i, 0] += zeros
                    tapes[i, t] = 0xFF
                    stats[3] += 1
                else:
                    stats[4] += 1
    Q = tape_charge(tapes)
    side = 2 * radius + 1
    offs = np.empty((side * side - 1, 2), np.int64)
    k = 0
    for dy in range(-radius, radius + 1):
        for dx in range(-radius, radius + 1):
            if dx != 0 or dy != 0:
                offs[k, 0] = dx
                offs[k, 1] = dy
                k += 1
    nnb = k
    order = np.random.permutation(N)
    taken = np.zeros(N, np.bool_)
    nbperm = np.arange(nnb)
    strip = np.empty(STRIP, np.uint8)
    wmat = np.zeros((2, 2), np.int64)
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
        wmat[:, :] = 0
        stats[1] += _pair_and_run(tapes, pool, store, Q, i, j, cap, act, wmat, strip, execute, bath, kwork)
        stats[2] += wmat.sum()
    stats[7] += bath[0]
    # 2. thermal noise: conserved bit flips (energy changes of noise flips are heat, unpaid)
    nbits = N * TAPE * 8
    nflip = np.random.binomial(nbits, mut_rate)
    for _ in range(nflip):
        b = np.random.randint(0, nbits)
        cell = b // (TAPE * 8)
        byte = (b // 8) % TAPE
        bit = b % 8
        old = np.int64(tapes[cell, byte])
        new = old ^ (1 << bit)
        if new > old:
            if pool[cell, 1] > 0:
                pool[cell, 1] -= 1
                pool[cell, 0] += 1
                tapes[cell, byte] = new
                stats[5] += 1
            else:
                stats[6] += 1
        else:
            if pool[cell, 0] > 0:
                pool[cell, 0] -= 1
                pool[cell, 1] += 1
                tapes[cell, byte] = new
                stats[5] += 1
            else:
                stats[6] += 1
    # 3. pool diffusion (exactly conservative)
    if diff_frac > 0:
        share = np.empty((N, 2), np.int64)
        for i in range(N):
            for t in range(2):
                share[i, t] = np.int64(pool[i, t] * diff_frac / 4.0)
        for i in range(N):
            x = i % W
            y = i // W
            for t in range(2):
                s = share[i, t]
                if s == 0:
                    continue
                pool[i, t] -= 4 * s
                pool[y * W + (x + 1) % W, t] += s
                pool[y * W + (x - 1) % W, t] += s
                pool[((y + 1) % H) * W + x, t] += s
                pool[((y - 1) % H) * W + x, t] += s


def total_charge(tapes, pool):
    """Tapes' charge plus pools' charge (a free 0 counts +1, a free 1 counts -1). Conserved."""
    return int(tape_charge(tapes).sum()) + int(pool[:, 0].sum()) - int(pool[:, 1].sum())


def total_ones(tapes, pool):
    return int(np.unpackbits(tapes).sum()) + int(pool[:, 1].sum())


class UWorld:
    def __init__(self, W=128, H=128, radius=2, Q0=64.0, rate=1e-3, cap=4096, act=32, k=8, execute=True,
                 mut_rate=1.2e-4, diff_frac=0.10, pool0=64, mixed=False, store0=0, seed=0):
        self.params = dict(W=W, H=H, radius=radius, Q0=Q0, rate=rate, cap=cap, act=act, k=k, execute=execute,
                           mut_rate=mut_rate, diff_frac=diff_frac, pool0=pool0, mixed=mixed,
                           store0=store0, seed=seed, physics='unified-U1')
        rng = np.random.default_rng(seed)
        self.W, self.H = W, H
        N = W * H
        self.tapes = rng.integers(0, 256, size=(N, TAPE), dtype=np.uint8)
        self.pool = np.full((N, 2), pool0, dtype=np.int64)
        self.store = np.full(N, store0, dtype=np.int64)
        xs = np.arange(N) % W
        half = (W - 1) / 2.0
        self.rate = rate * (1 - np.abs(xs - half) / half)
        self.cap = int(cap)
        self.epoch_n = 0
        seed_rng_u(np.int64(seed) + 1)
        self.stats = np.zeros(8, np.int64)

    def step(self):
        p = self.params
        self.stats[:] = 0
        epoch_u(self.tapes, self.pool, self.store, self.rate, self.W, self.H, p['radius'],
                float(p['Q0']), self.cap, int(p['act']), p['execute'], p['mut_rate'], p['diff_frac'],
                self.stats, p['mixed'], int(p['k']))
        self.epoch_n += 1
        return self.stats.copy()


@njit(cache=True)
def _sample_u(tapes, pool, store, W, H, radius, Q0, cap, act, kwork, mixed, n_inter, seed,
              out_old, out_new, out_cat, out_meta):
    """Milestone 3 detector sampler under unified physics (see raf._sample): replays
    interactions from a frozen soup with charge binding and byte-energy budgets."""
    np.random.seed(seed)
    N = W * H
    Q = tape_charge(tapes)
    side = 2 * radius + 1
    offs = np.empty((side * side - 1, 2), np.int64)
    k = 0
    for dy in range(-radius, radius + 1):
        for dx in range(-radius, radius + 1):
            if dx != 0 or dy != 0:
                offs[k, 0] = dx
                offs[k, 1] = dy
                k += 1
    nnb = k
    nbperm = np.arange(nnb)
    strip = np.empty(STRIP, np.uint8)
    p2 = np.empty(2, np.int64)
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
        p2[0] = pool[i, 0]
        p2[1] = pool[i, 1]
        s[0] = store[i] + store[j] + act
        wmat[:, :] = 0
        run_strip_u(strip, p2, s, cap * 2, wmat, kwork)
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


def sample_events_u(world, n_inter=10000, seed=0):
    """Event sample from a UWorld, in the format raf.analyse expects."""
    p = world.params
    cap = 2 * n_inter
    old = np.empty((cap, TAPE), np.uint8); new = np.empty((cap, TAPE), np.uint8)
    cat = np.empty((cap, TAPE), np.uint8); meta = np.zeros((cap, 3), np.int64)
    E, ran = _sample_u(world.tapes, world.pool, world.store, world.W, world.H, p['radius'],
                       float(p['Q0']), world.cap, int(p['act']), int(p['k']), p['mixed'],
                       n_inter, seed, old, new, cat, meta)
    return dict(old=old[:E], new=new[:E], cat=cat[:E], meta=meta[:E], ran=ran, n_inter=n_inter)
