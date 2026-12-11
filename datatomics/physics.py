"""The one designed layer: artificial physics for a soup of bit-string programs.

World
-----
* A W x H toroidal grid, one 64-byte tape per cell (512 bits).
* Each cell has a free pool of loose bits: pool[i, 0] = free 0s, pool[i, 1] = free 1s.
* Each cell has an energy store.

Dials (all off == BFF, Aguera y Arcas et al. 2024, spatial variant)
-----
* conserve : bits are matter. Every write must be paid for out of the local pool.
* energy   : every executed step costs one token; tokens arrive as a left-to-right gradient.
* width    : recognition width w in 0..16. A pair binds iff hamming(probe, site) <= w,
             probe = last 2 bytes of initiator, site = last 2 bytes of partner (homophilic).
* execute  : False gives the matched null (tapes meet and mutate but never run).
"""
import numpy as np
from numba import njit

TAPE = 64
STRIP = 2 * TAPE
MAX_STEPS = 8192

OP_H0_DEC = ord('<')
OP_H0_INC = ord('>')
OP_H1_DEC = ord('{')
OP_H1_INC = ord('}')
OP_DEC = ord('-')
OP_INC = ord('+')
OP_COPY01 = ord('.')
OP_COPY10 = ord(',')
OP_LOOP = ord('[')
OP_END = ord(']')


@njit(cache=True, inline='always')
def popcount8(x):
    x = x - ((x >> 1) & 0x55)
    x = (x & 0x33) + ((x >> 2) & 0x33)
    return (x + (x >> 4)) & 0x0F


@njit(cache=True)
def write_byte(strip, pos, new, pool, conserve):
    """Write `new` at strip[pos]. Under conservation, pay from pool = [free0, free1].
    Returns 1 if written, 0 if the pool could not pay (write fails, byte unchanged)."""
    old = np.int64(strip[pos])
    new = np.int64(new) & 0xFF
    if old == new:
        return 1
    if conserve:
        up = popcount8(new & (~old & 0xFF))     # 0 -> 1 flips: consume free 1s
        down = popcount8(old & (~new & 0xFF))   # 1 -> 0 flips: consume free 0s
        net = up - down                         # net free 1s consumed
        if net > 0 and pool[1] < net:
            return 0
        if net < 0 and pool[0] < -net:
            return 0
        pool[1] -= net
        pool[0] += net
    strip[pos] = new
    return 1


@njit(cache=True)
def run_strip(strip, pool, conserve, budget):
    """Execute the 128-byte strip in place as a BFF program.
    Returns (steps_taken, writes_ok, writes_failed)."""
    n = strip.shape[0]
    # BFF (cubff, BFF_HEADS): the first two bytes set the heads; execution starts at byte 2
    h0 = np.int64(strip[0]) % n
    h1 = np.int64(strip[1]) % n
    ip = 2
    steps = 0
    wok = 0
    wfail = 0
    limit = min(budget, MAX_STEPS)
    while steps < limit:
        if ip < 0 or ip >= n:
            break
        c = strip[ip]
        if c == OP_H0_DEC:
            h0 = (h0 - 1) % n
        elif c == OP_H0_INC:
            h0 = (h0 + 1) % n
        elif c == OP_H1_DEC:
            h1 = (h1 - 1) % n
        elif c == OP_H1_INC:
            h1 = (h1 + 1) % n
        elif c == OP_DEC:
            r = write_byte(strip, h0, (np.int64(strip[h0]) - 1) & 0xFF, pool, conserve)
            wok += r
            wfail += 1 - r
        elif c == OP_INC:
            r = write_byte(strip, h0, (np.int64(strip[h0]) + 1) & 0xFF, pool, conserve)
            wok += r
            wfail += 1 - r
        elif c == OP_COPY01:
            r = write_byte(strip, h1, strip[h0], pool, conserve)
            wok += r
            wfail += 1 - r
        elif c == OP_COPY10:
            r = write_byte(strip, h0, strip[h1], pool, conserve)
            wok += r
            wfail += 1 - r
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
                ip = j - 1  # sits on the matching ']'; ip += 1 below moves past it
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
                ip = j + 1  # sits on the matching '['; ip += 1 below moves past it
        steps += 1
        ip += 1
    return steps, wok, wfail


@njit(cache=True, inline='always')
def binds(tapes, i, j, width, complement):
    if width >= 16:
        return True
    # tag = last two bytes. homophilic: tags must match; complementary: tag must match
    # the bitwise complement of the partner's tag (like base pairing), so copies of one
    # tag never bind each other.
    flip = 0xFF if complement else 0
    d = popcount8(np.int64(tapes[i, TAPE - 2]) ^ (np.int64(tapes[j, TAPE - 2]) ^ flip)) + \
        popcount8(np.int64(tapes[i, TAPE - 1]) ^ (np.int64(tapes[j, TAPE - 1]) ^ flip))
    return d <= width


@njit(cache=True)
def seed_rng(seed):
    np.random.seed(seed)


@njit(cache=True)
def epoch(tapes, pool, energy, inflow, W, H, radius, conserve, use_energy, cap,
          width, execute, mut_rate, diff_frac, stats, complement=False, mixed=False):
    """Advance the world by one epoch, in place.
    stats (int64[8]) accumulates: pairs, steps, writes_ok, writes_failed, mut_ok, mut_failed."""
    N = W * H
    # 1. energy inflow
    if use_energy:
        for i in range(N):
            e = energy[i] + inflow[i]
            energy[i] = e if e < cap else cap
    # 2. neighbourhood offsets (Chebyshev radius, excluding self)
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
                # well-mixed control: candidates drawn from anywhere in the world
                j = np.random.randint(0, N)
                if j == i:
                    continue
            else:
                o = nbperm[q]
                j = ((y + offs[o, 1]) % H) * W + ((x + offs[o, 0]) % W)
            if taken[j]:
                continue
            if binds(tapes, i, j, width, complement):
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
        if use_energy:
            budget = energy[i] + energy[j]
        else:
            budget = MAX_STEPS
        if budget <= 0:
            continue
        strip[:TAPE] = tapes[i]
        strip[TAPE:] = tapes[j]
        steps, wok, wfail = run_strip(strip, pool[i], conserve, budget)
        tapes[i] = strip[:TAPE]
        tapes[j] = strip[TAPE:]
        stats[1] += steps
        stats[2] += wok
        stats[3] += wfail
        if use_energy:
            take = steps if steps < energy[i] else energy[i]
            energy[i] -= take
            energy[j] -= steps - take
    # 3. background mutation: per-bit flips, each paid for under conservation
    nbits = N * TAPE * 8
    nflip = np.random.binomial(nbits, mut_rate)
    for _ in range(nflip):
        b = np.random.randint(0, nbits)
        cell = b // (TAPE * 8)
        byte = (b // 8) % TAPE
        bit = b % 8
        old = np.int64(tapes[cell, byte])
        new = old ^ (1 << bit)
        if not conserve:
            tapes[cell, byte] = new
            stats[4] += 1
            continue
        if new > old:  # 0 -> 1 needs a free 1
            if pool[cell, 1] > 0:
                pool[cell, 1] -= 1
                pool[cell, 0] += 1
                tapes[cell, byte] = new
                stats[4] += 1
            else:
                stats[5] += 1
        else:
            if pool[cell, 0] > 0:
                pool[cell, 0] -= 1
                pool[cell, 1] += 1
                tapes[cell, byte] = new
                stats[4] += 1
            else:
                stats[5] += 1
    # 4. pool diffusion to the 4 von Neumann neighbours (exactly conservative)
    if conserve and diff_frac > 0:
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


def total_ones(tapes, pool):
    """World's total count of 1 bits (tapes + free pools). Conserved when conserve=True."""
    return int(np.unpackbits(tapes).sum()) + int(pool[:, 1].sum())


class World:
    """Container for state + parameters. All randomness flows from `seed`."""

    def __init__(self, W=128, H=128, radius=2, conserve=True, use_energy=True,
                 J=256, cap_mult=4, width=6, execute=True, mut_rate=1.2e-4,
                 diff_frac=0.10, pool0=64, complement=False, mixed=False,
                 gradient='linear', seed=0):
        self.params = dict(W=W, H=H, radius=radius, conserve=conserve, use_energy=use_energy,
                           J=J, cap_mult=cap_mult, width=width, execute=execute,
                           mut_rate=mut_rate, diff_frac=diff_frac, pool0=pool0,
                           complement=complement, mixed=mixed, gradient=gradient, seed=seed)
        rng = np.random.default_rng(seed)
        self.W, self.H = W, H
        N = W * H
        self.tapes = rng.integers(0, 256, size=(N, TAPE), dtype=np.uint8)
        self.pool = np.full((N, 2), pool0, dtype=np.int64)
        xs = np.arange(N) % W
        # linear gradient: J at x=0 down to 0 at x=W-1
        if gradient == 'symmetric':
            # rich in the middle column, zero at both edges: no cliff at the torus seam
            half = (W - 1) / 2.0
            self.inflow = np.round(J * (1 - np.abs(xs - half) / half)).astype(np.int64)
        else:
            self.inflow = np.round(J * (1 - xs / max(W - 1, 1))).astype(np.int64)
        self.cap = int(cap_mult * J)
        self.energy = np.zeros(N, dtype=np.int64)
        self.epoch_n = 0
        seed_rng(np.int64(seed) + 1)
        self.stats = np.zeros(8, np.int64)

    def load_soup(self, path):
        """Restart from a saved soup (tapes, pools, energy)."""
        d = np.load(path)
        assert d['tapes'].shape == self.tapes.shape
        self.tapes[:] = d['tapes']
        self.pool[:] = d['pool']
        self.energy[:] = np.minimum(d['energy'], self.cap)

    def step(self):
        p = self.params
        self.stats[:] = 0
        epoch(self.tapes, self.pool, self.energy, self.inflow, self.W, self.H, p['radius'],
              p['conserve'], p['use_energy'], self.cap, p['width'], p['execute'],
              p['mut_rate'], p['diff_frac'], self.stats, p['complement'], p['mixed'])
        self.epoch_n += 1
        return self.stats.copy()
