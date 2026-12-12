"""Bound-state Datatoms on the reversible block world (B1). See results/B1_PREREGISTRATION.md.

Each cell has four digiton slots at TL, TR, BR, BL (k = 0..3, clockwise), packed 3 bits per slot
into C[s] (uint16): 0 = empty, v = 1..4 = digiton v - 1 (00, 01, 10, 11). A full cell is a Datatom.
The field (four channels) and its dynamics are revworld's, with heat conduction (scatter) on.

Energy (in quanta, positive = binding):
  chemistry: touching complementary faces of neighbouring cells, both digitons active (fewer than
             two complementary filled neighbours inside their own cell): ionic 4, covalent 2.
  strong:    inside each cell, each pair of adjacent filled slots binds S quanta
             (mode 1 'flat': any two digitons; mode 2 'comp': only complementary pairs; mode 0: none).
Matter moves (all involutions, gated by the gate channel as in revworld): swap columns, swap rows,
turn every cell (J/K pair-swaps on the rotation orbit), and HOP: swap the contents of one facing
slot pair across an internal edge of the block (a digiton moves to a neighbour's empty slot, or two
facing digitons trade places). Every move pays its energy change to or from the field, as in
revworld (at most 12 quanta, in diagonal pairs).
"""
import numpy as np
from numba import njit

from datatomics.revworld import field_half

E_IONIC = 4
E_COVALENT = 2


@njit(cache=True, inline='always')
def slot(C, k):
    return (C >> (3 * k)) & 7


@njit(cache=True, inline='always')
def rotc(C):
    return ((C << 3) | (C >> 9)) & 0xFFF


@njit(cache=True, inline='always')
def rotcc(C):
    return ((C >> 3) | ((C & 7) << 9)) & 0xFFF


@njit(cache=True)
def orbit_info(C):
    r1 = rotc(C); r2 = rotc(r1); r3 = rotc(r2)
    if r1 == C:
        return 1, 0
    size = 2 if r2 == C else 4
    m = C
    if r1 < m: m = r1
    if r2 < m: m = r2
    if r3 < m: m = r3
    x = m
    for i in range(4):
        if x == C:
            return size, i
        x = rotc(x)
    return size, 0


@njit(cache=True)
def turn_J(C):
    size, i = orbit_info(C)
    if size == 1:
        return C
    if size == 2:
        return rotc(C)
    return rotc(C) if i % 2 == 0 else rotcc(C)


@njit(cache=True)
def turn_K(C):
    size, i = orbit_info(C)
    if size != 4:
        return C
    return rotc(C) if i % 2 == 1 else rotcc(C)


@njit(cache=True, inline='always')
def comp(u, v):
    """u, v slot values (1..4): complementary digitons?"""
    return ((u - 1) ^ (v - 1)) == 3


@njit(cache=True, inline='always')
def active(C, k):
    v = slot(C, k)
    if v == 0:
        return False
    n = 0
    a = slot(C, (k + 1) % 4); b = slot(C, (k + 3) % 4)
    if a and comp(v, a): n += 1
    if b and comp(v, b): n += 1
    return n < 2


@njit(cache=True, inline='always')
def pair_e(Cu, ku, Cv, kv):
    u = slot(Cu, ku); v = slot(Cv, kv)
    if u == 0 or v == 0 or not comp(u, v):
        return 0
    if not (active(Cu, ku) and active(Cv, kv)):
        return 0
    return E_IONIC if (u == 1 or u == 4) else E_COVALENT


@njit(cache=True, inline='always')
def edge_h(C, u, v):
    if C[u] == 0 or C[v] == 0:
        return 0
    return pair_e(C[u], 1, C[v], 0) + pair_e(C[u], 2, C[v], 3)


@njit(cache=True, inline='always')
def edge_v(C, u, v):
    if C[u] == 0 or C[v] == 0:
        return 0
    return pair_e(C[u], 3, C[v], 0) + pair_e(C[u], 2, C[v], 1)


@njit(cache=True, inline='always')
def strong(C, mode, S):
    if mode == 0 or C == 0:
        return 0
    e = 0
    for k in range(4):
        a = slot(C, k); b = slot(C, (k + 1) % 4)
        if a and b and (mode == 1 or comp(a, b)):
            e += S
    return e


@njit(cache=True)
def total_energy(C, L, mode, S):
    e = 0
    for y in range(L):
        for x in range(L):
            s = y * L + x
            e += edge_h(C, s, y * L + (x + 1) % L) + edge_v(C, s, ((y + 1) % L) * L + x)
            e += strong(C[s], mode, S)
    return e


@njit(cache=True)
def block_energy(C, L, x0, y0, mode, S):
    xm = (x0 - 1) % L; x1 = (x0 + 1) % L; x2 = (x0 + 2) % L
    ym = (y0 - 1) % L; y1 = (y0 + 1) % L; y2 = (y0 + 2) % L
    a = y0 * L + x0; b = y0 * L + x1; c = y1 * L + x1; d = y1 * L + x0
    e = edge_h(C, a, b) + edge_h(C, d, c) + edge_v(C, a, d) + edge_v(C, b, c)
    e += edge_v(C, ym * L + x0, a) + edge_v(C, ym * L + x1, b)
    e += edge_v(C, d, y2 * L + x0) + edge_v(C, c, y2 * L + x1)
    e += edge_h(C, y0 * L + xm, a) + edge_h(C, y1 * L + xm, d)
    e += edge_h(C, b, y0 * L + x2) + edge_h(C, c, y1 * L + x2)
    e += strong(C[a], mode, S) + strong(C[b], mode, S) + strong(C[c], mode, S) + strong(C[d], mode, S)
    return e


@njit(cache=True, inline='always')
def set_slot(C, k, v):
    return (C & ~(7 << (3 * k)) & 0xFFF) | (v << (3 * k))


@njit(cache=True)
def _block_move(C, O, F, L, x0, y0, t, mode, S, stats):
    """stats: accepted, refused, quanta exchanged, hops accepted (moving or trading digitons)."""
    x1 = (x0 + 1) % L; y1 = (y0 + 1) % L
    a = y0 * L + x0; b = y0 * L + x1; c = y1 * L + x1; d = y1 * L + x0
    if (O[a] | O[b] | O[c] | O[d]) == 0:
        return
    gch = t % 4
    gm = 1 << gch
    g = 0
    if F[a] & gm: g |= 1
    if F[b] & gm: g |= 2
    if F[c] & gm: g |= 4
    if F[d] & gm: g |= 8
    if g == 0:
        return
    if g & 1:
        move = 0
    elif g & 2:
        move = 1
    elif g & 4:
        move = 2
    else:
        move = 3
    ca = C[a]; cb = C[b]; cc = C[c]; cd = C[d]
    e0 = block_energy(C, L, x0, y0, mode, S)
    if move == 0:
        C[a] = cb; C[b] = ca; C[d] = cc; C[c] = cd
    elif move == 1:
        C[a] = cd; C[d] = ca; C[b] = cc; C[c] = cb
    elif move == 2:
        useJ = (t // 2) % 2 == 0
        for s in (a, b, c, d):
            if C[s]:
                C[s] = turn_J(C[s]) if useJ else turn_K(C[s])
    else:
        h = (t // 4) % 8
        # facing slot pairs across the block's internal edges
        if h == 0:   u = a; ku = 1; v = b; kv = 0
        elif h == 1: u = a; ku = 2; v = b; kv = 3
        elif h == 2: u = d; ku = 1; v = c; kv = 0
        elif h == 3: u = d; ku = 2; v = c; kv = 3
        elif h == 4: u = a; ku = 3; v = d; kv = 0
        elif h == 5: u = a; ku = 2; v = d; kv = 1
        elif h == 6: u = b; ku = 3; v = c; kv = 0
        else:        u = b; ku = 2; v = c; kv = 1
        su = slot(C[u], ku); sv = slot(C[v], kv)
        if su == sv:
            return
        C[u] = set_slot(C[u], ku, sv); C[v] = set_slot(C[v], kv, su)
    if C[a] == ca and C[b] == cb and C[c] == cc and C[d] == cd:
        return
    dN = block_energy(C, L, x0, y0, mode, S) - e0
    if dN != 0:
        k = dN if dN > 0 else -dN
        ok = (k % 2 == 0) and (k // 2 <= 6)
        need1 = dN < 0
        if ok:
            n = 0
            for ch in range(4):
                if ch == gch:
                    continue
                m = 1 << ch
                for pr in range(2):
                    if n >= k // 2:
                        break
                    p = a if pr == 0 else b
                    q = c if pr == 0 else d
                    if ((F[p] & m) != 0) != need1 or ((F[q] & m) != 0) != need1:
                        ok = False
                    n += 1
        if not ok:
            C[a] = ca; C[b] = cb; C[c] = cc; C[d] = cd
            stats[1] += 1
            return
        n = 0
        for ch in range(4):
            if ch == gch:
                continue
            m = 1 << ch
            for pr in range(2):
                if n >= k // 2:
                    break
                p = a if pr == 0 else b
                q = c if pr == 0 else d
                F[p] ^= m; F[q] ^= m
                n += 1
        stats[2] += k
    O[a] = 1 if C[a] else 0; O[b] = 1 if C[b] else 0
    O[c] = 1 if C[c] else 0; O[d] = 1 if C[d] else 0
    stats[0] += 1
    if move == 3:
        stats[3] += 1


@njit(cache=True)
def matter_half(C, O, F, L, t, mode, S, inverse, stats):
    p = t % 2
    nb = L // 2
    for j in range(4):
        col = 3 - j if inverse else j
        cx = col % 2; cy = col // 2
        for by in range(cy, nb, 2):
            y0 = (2 * by + p) % L
            for bx in range(cx, nb, 2):
                x0 = (2 * bx + p) % L
                _block_move(C, O, F, L, x0, y0, t, mode, S, stats)


@njit(cache=True)
def run_ticks(C, O, F, L, t0, n, mode, S, stats, inverse):
    if not inverse:
        for t in range(t0, t0 + n):
            field_half(F, O, L, t, False, True)
            matter_half(C, O, F, L, t, mode, S, False, stats)
    else:
        for t in range(t0 - 1, t0 - n - 1, -1):
            matter_half(C, O, F, L, t, mode, S, True, stats)
            field_half(F, O, L, t, True, True)


def byte_to_cell(b):
    c = 0
    for k in range(4):
        c |= (((b >> (6 - 2 * k)) & 3) + 1) << (3 * k)
    return c


class BWorld:
    MODES = {'none': 0, 'flat': 1, 'comp': 2}

    def __init__(self, L, mode='flat', S=6, atoms=0.0, loose=0.0, field=0.0, seed=0):
        """atoms: density of full random Datatoms; loose: chance each slot holds a random digiton."""
        assert L % 4 == 0
        self.L = L; self.mode = self.MODES[mode]; self.S = S
        rng = np.random.default_rng(seed)
        C = np.zeros(L * L, np.int64)
        full = rng.random(L * L) < atoms
        for s in np.nonzero(full)[0]:
            C[s] = byte_to_cell(int(rng.integers(0, 256)))
        if loose > 0:
            for s in range(L * L):
                if full[s]:
                    continue
                for k in range(4):
                    if rng.random() < loose:
                        C[s] |= int(rng.integers(1, 5)) << (3 * k)
        self.C = C.astype(np.uint16)
        self.O = (self.C != 0).astype(np.uint8)
        self.F = np.zeros(L * L, np.uint8)
        for ch in range(4):
            self.F |= ((rng.random(L * L) < field).astype(np.uint8) << ch)
        self.t = 0
        self.stats = np.zeros(4, np.int64)

    def run(self, n):
        run_ticks(self.C, self.O, self.F, self.L, self.t, n, self.mode, self.S, self.stats, False)
        self.t += n

    def rewind(self, n):
        run_ticks(self.C, self.O, self.F, self.L, self.t, n, self.mode, self.S, self.stats, True)
        self.t -= n

    def snapshot(self):
        return (self.C.copy(), self.F.copy(), self.t)

    def same(self, snap):
        return snap[2] == self.t and np.array_equal(snap[0], self.C) and np.array_equal(snap[1], self.F)

    def quanta(self):
        return int(sum(((self.F >> ch) & 1).sum() for ch in range(4)))

    def energy(self):
        return self.quanta() - int(total_energy(self.C, self.L, self.mode, self.S))

    def slots(self):
        return np.stack([(self.C >> (3 * k)) & 7 for k in range(4)], axis=1)

    def digiton_counts(self):
        s = self.slots()
        return [int((s == v).sum()) for v in range(1, 5)]

    def full_fraction(self):
        """Share of digitons sitting in full cells."""
        s = self.slots()
        filled = (s > 0).sum(axis=1)
        tot = filled.sum()
        return float(filled[filled == 4].sum() / tot) if tot else 0.0

    def cell_size_hist(self):
        filled = (self.slots() > 0).sum(axis=1)
        return [int((filled == k).sum()) for k in range(5)]
