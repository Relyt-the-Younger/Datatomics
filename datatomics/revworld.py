"""Reversible block world (stages 0-2, bond energy code present). See results/R0-2_PREREGISTRATION.md.

State per cell (index s = y * L + x on an L x L torus, L a multiple of 4):
  O[s]  occupancy (0/1)
  M[s]  Datatom byte: four digitons in a 2x2 square, pair k at TL, TR, BR, BL for k = 0..3
        (pair 0 = bits 7-6), as in C2
  F[s]  four field channels, bit c = channel c (one quantum or none)
  ID[s] label that rides with the Datatom (not physics; -1 when empty)

One tick t: field half then matter half, both on Margolus partition p = t % 2.
inverse_tick(t) undoes tick(t) exactly.
"""
import numpy as np
from numba import njit

E_IONIC = 4
E_COVALENT = 2


# ---------------------------------------------------------------- digitons and rotations

@njit(cache=True, inline='always')
def digit(b, k):
    return (b >> (6 - 2 * k)) & 3


@njit(cache=True, inline='always')
def rot_cw(b):
    return ((b >> 2) | ((b & 3) << 6)) & 0xFF


@njit(cache=True, inline='always')
def rot_ccw(b):
    return ((b << 2) & 0xFF) | (b >> 6)


@njit(cache=True)
def orbit_info(b):
    """Return (orbit size, index of b counted clockwise from the orbit's minimum)."""
    r1 = rot_cw(b); r2 = rot_cw(r1); r3 = rot_cw(r2)
    if r1 == b:
        return 1, 0
    if r2 == b:
        size = 2
    else:
        size = 4
    c = b
    if r1 < c: c = r1
    if r2 < c: c = r2
    if r3 < c: c = r3
    x = c
    for i in range(4):
        if x == b:
            return size, i
        x = rot_cw(x)
    return size, 0


@njit(cache=True)
def turn_J(b):
    """Involution pairing orbit positions 0<->1, 2<->3."""
    size, i = orbit_info(b)
    if size == 1:
        return b
    if size == 2:
        return rot_cw(b)
    return rot_cw(b) if i % 2 == 0 else rot_ccw(b)


@njit(cache=True)
def turn_K(b):
    """Involution pairing orbit positions 1<->2, 3<->0 (identity on size-2 orbits)."""
    size, i = orbit_info(b)
    if size != 4:
        return b
    return rot_cw(b) if i % 2 == 1 else rot_ccw(b)


# ---------------------------------------------------------------- bond energy

@njit(cache=True, inline='always')
def active(b, k):
    d = digit(b, k)
    n = 0
    if d ^ digit(b, (k + 1) % 4) == 3:
        n += 1
    if d ^ digit(b, (k + 3) % 4) == 3:
        n += 1
    return n < 2


@njit(cache=True, inline='always')
def pair_e(bu, ku, bv, kv):
    if not (active(bu, ku) and active(bv, kv)):
        return 0
    p = digit(bu, ku); q = digit(bv, kv)
    if p ^ q != 3:
        return 0
    return E_IONIC if (p == 0 or p == 3) else E_COVALENT


@njit(cache=True, inline='always')
def edge_h(O, M, u, v):
    """Bond energy (positive quanta) between u (left) and v (right)."""
    if O[u] == 0 or O[v] == 0:
        return 0
    return pair_e(M[u], 1, M[v], 0) + pair_e(M[u], 2, M[v], 3)


@njit(cache=True, inline='always')
def edge_v(O, M, u, v):
    """Bond energy between u (top) and v (bottom)."""
    if O[u] == 0 or O[v] == 0:
        return 0
    return pair_e(M[u], 3, M[v], 0) + pair_e(M[u], 2, M[v], 1)


@njit(cache=True)
def total_bond(O, M, L):
    e = 0
    for y in range(L):
        for x in range(L):
            s = y * L + x
            e += edge_h(O, M, s, y * L + (x + 1) % L)
            e += edge_v(O, M, s, ((y + 1) % L) * L + x)
    return e


@njit(cache=True)
def block_bond(O, M, L, x0, y0):
    """Bond energy on all edges touching the block with top-left (x0, y0)."""
    xm = (x0 - 1) % L; x1 = (x0 + 1) % L; x2 = (x0 + 2) % L
    ym = (y0 - 1) % L; y1 = (y0 + 1) % L; y2 = (y0 + 2) % L
    a = y0 * L + x0; b = y0 * L + x1; c = y1 * L + x1; d = y1 * L + x0
    e = 0
    # internal
    e += edge_h(O, M, a, b) + edge_h(O, M, d, c) + edge_v(O, M, a, d) + edge_v(O, M, b, c)
    # external
    e += edge_v(O, M, ym * L + x0, a) + edge_v(O, M, ym * L + x1, b)
    e += edge_v(O, M, d, y2 * L + x0) + edge_v(O, M, c, y2 * L + x1)
    e += edge_h(O, M, y0 * L + xm, a) + edge_h(O, M, y1 * L + xm, d)
    e += edge_h(O, M, b, y0 * L + x2) + edge_h(O, M, c, y1 * L + x2)
    return e


# ---------------------------------------------------------------- field half

@njit(cache=True)
def field_half(F, O, L, t, inverse, scatter=False):
    p = t % 2
    cw = ((t // 2) % 2 == 0) != inverse
    for by in range(L // 2):
        y0 = (2 * by + p) % L; y1 = (y0 + 1) % L
        for bx in range(L // 2):
            x0 = (2 * bx + p) % L; x1 = (x0 + 1) % L
            a = y0 * L + x0; b = y0 * L + x1; c = y1 * L + x1; d = y1 * L + x0
            inmatter = (O[a] | O[b] | O[c] | O[d]) != 0
            if inmatter and not scatter:
                continue
            fa = F[a]; fb = F[b]; fc = F[c]; fd = F[d]
            na = 0; nb = 0; nc = 0; nd = 0
            for ch in range(4):
                m = 1 << ch
                ta = (fa & m) != 0; tb = (fb & m) != 0; tc = (fc & m) != 0; td = (fd & m) != 0
                if inmatter or (ta and tc and not tb and not td) or (tb and td and not ta and not tc):
                    if cw:   # TL->TR->BR->BL->TL
                        ra = td; rb = ta; rc = tb; rd = tc
                    else:
                        ra = tb; rb = tc; rc = td; rd = ta
                else:        # half turn
                    ra = tc; rb = td; rc = ta; rd = tb
                if ra: na |= m
                if rb: nb |= m
                if rc: nc |= m
                if rd: nd |= m
            F[a] = na; F[b] = nb; F[c] = nc; F[d] = nd


# ---------------------------------------------------------------- matter half

@njit(cache=True)
def _block_move(M, O, F, ID, L, x0, y0, t, bonds, stats):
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
        return
    # save old
    oa = O[a]; ob = O[b]; oc = O[c]; od = O[d]
    ma = M[a]; mb = M[b]; mc = M[c]; md = M[d]
    ia = ID[a]; ib = ID[b]; ic = ID[c]; idd = ID[d]
    e0 = 0
    if bonds:
        e0 = block_bond(O, M, L, x0, y0)
    if move == 0:      # swap columns: a<->b, d<->c
        O[a] = ob; O[b] = oa; O[d] = oc; O[c] = od
        M[a] = mb; M[b] = ma; M[d] = mc; M[c] = md
        ID[a] = ib; ID[b] = ia; ID[d] = ic; ID[c] = idd
    elif move == 1:    # swap rows: a<->d, b<->c
        O[a] = od; O[d] = oa; O[b] = oc; O[c] = ob
        M[a] = md; M[d] = ma; M[b] = mc; M[c] = mb
        ID[a] = idd; ID[d] = ia; ID[b] = ic; ID[c] = ib
    else:              # turn every Datatom
        useJ = (t // 2) % 2 == 0
        for s in (a, b, c, d):
            if O[s]:
                M[s] = turn_J(M[s]) if useJ else turn_K(M[s])
    changed = (O[a] != oa or O[b] != ob or O[c] != oc or O[d] != od or
               M[a] != ma or M[b] != mb or M[c] != mc or M[d] != md)
    if not changed:
        return
    if bonds:
        e1 = block_bond(O, M, L, x0, y0)
        dN = e1 - e0      # bond energy is positive when bonded; released bond energy goes to field
        if dN != 0:
            k = dN if dN > 0 else -dN
            ok = (k % 2 == 0) and (k // 2 <= 6)
            if ok:
                need = 0 if dN > 0 else 1   # slot state required before
                n = 0
                for ch in range(4):
                    if ch == gch:
                        continue
                    m = 1 << ch
                    for pr in range(2):
                        if n >= k // 2:
                            break
                        u = a if pr == 0 else b
                        v = c if pr == 0 else d
                        if ((F[u] & m) != 0) != (need == 1) or ((F[v] & m) != 0) != (need == 1):
                            ok = False
                        n += 1
            if not ok:
                O[a] = oa; O[b] = ob; O[c] = oc; O[d] = od
                M[a] = ma; M[b] = mb; M[c] = mc; M[d] = md
                ID[a] = ia; ID[b] = ib; ID[c] = ic; ID[d] = idd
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
                    u = a if pr == 0 else b
                    v = c if pr == 0 else d
                    F[u] ^= m; F[v] ^= m
                    n += 1
            stats[2] += k
    stats[0] += 1


@njit(cache=True)
def matter_half(M, O, F, ID, L, t, bonds, inverse, stats):
    """stats: accepted moves, refused moves, quanta exchanged."""
    p = t % 2
    nb = L // 2
    for j in range(4):
        col = 3 - j if inverse else j
        cx = col % 2; cy = col // 2
        for by in range(cy, nb, 2):
            y0 = (2 * by + p) % L
            for bx in range(cx, nb, 2):
                x0 = (2 * bx + p) % L
                _block_move(M, O, F, ID, L, x0, y0, t, bonds, stats)


# ---------------------------------------------------------------- world

class World:
    def __init__(self, L, matter_density=0.0, field_density=0.0, seed=0, move_matter=True,
                 bonds=False, scatter=True):
        assert L % 4 == 0
        self.scatter = scatter   # quanta turn a quarter turn in blocks with matter instead of bouncing
        self.L = L
        rng = np.random.default_rng(seed)
        self.O = (rng.random(L * L) < matter_density).astype(np.uint8)
        self.M = np.where(self.O == 1, rng.integers(0, 256, L * L), 0).astype(np.uint8)
        self.F = np.zeros(L * L, np.uint8)
        for ch in range(4):
            self.F |= ((rng.random(L * L) < field_density).astype(np.uint8) << ch)
        self.ID = np.where(self.O == 1, np.arange(L * L), -1).astype(np.int64)
        self.t = 0
        self.move_matter = move_matter
        self.bonds = bonds
        self.stats = np.zeros(3, np.int64)

    def tick(self):
        field_half(self.F, self.O, self.L, self.t, False, self.scatter)
        if self.move_matter:
            matter_half(self.M, self.O, self.F, self.ID, self.L, self.t, self.bonds, False,
                        self.stats)
        self.t += 1

    def untick(self):
        self.t -= 1
        if self.move_matter:
            matter_half(self.M, self.O, self.F, self.ID, self.L, self.t, self.bonds, True,
                        self.stats)
        field_half(self.F, self.O, self.L, self.t, True, self.scatter)

    def run(self, n):
        run_ticks(self.M, self.O, self.F, self.ID, self.L, self.t, n, self.move_matter,
                  self.bonds, self.stats, False, self.scatter)
        self.t += n

    def rewind(self, n):
        run_ticks(self.M, self.O, self.F, self.ID, self.L, self.t, n, self.move_matter,
                  self.bonds, self.stats, True, self.scatter)
        self.t -= n

    def snapshot(self):
        return (self.O.copy(), self.M.copy(), self.F.copy(), self.ID.copy(), self.t)

    def same(self, snap):
        O, M, F, ID, t = snap
        return (t == self.t and np.array_equal(O, self.O) and np.array_equal(M, self.M)
                and np.array_equal(F, self.F) and np.array_equal(ID, self.ID))

    def quanta(self):
        return int(sum(((self.F >> ch) & 1).sum() for ch in range(4)))

    def energy(self):
        # bond energy is potential energy -e (negative when bonded)
        return self.quanta() - (total_bond(self.O, self.M, self.L) if self.bonds else 0)

    def charge(self):
        z = 0
        for k in range(8):
            z += int((((self.M >> k) & 1) == 0)[self.O == 1].sum())
        n = int(self.O.sum())
        return 2 * z - 8 * n   # zeros minus ones

    def momentum(self):
        """Total field momentum (px, py) at the start of tick self.t."""
        return field_momentum(self.F, self.L, self.t)


@njit(cache=True)
def run_ticks(M, O, F, ID, L, t0, n, move_matter, bonds, stats, inverse, scatter):
    if not inverse:
        for t in range(t0, t0 + n):
            field_half(F, O, L, t, False, scatter)
            if move_matter:
                matter_half(M, O, F, ID, L, t, bonds, False, stats)
    else:
        for t in range(t0 - 1, t0 - n - 1, -1):
            if move_matter:
                matter_half(M, O, F, ID, L, t, bonds, True, stats)
            field_half(F, O, L, t, True, scatter)


@njit(cache=True)
def field_momentum(F, L, t):
    p = t % 2
    px = 0; py = 0
    for y in range(L):
        for x in range(L):
            f = F[y * L + x]
            if f == 0:
                continue
            n = 0
            for ch in range(4):
                n += (f >> ch) & 1
            left = (x - p) % 2 == 0
            topr = (y - p) % 2 == 0
            px += n if left else -n
            py += n if topr else -n
    return px, py


# ---------------------------------------------------------------- census (stage 3)

@njit(cache=True, inline='always')
def _cls(bu, ku, bv, kv):
    """0 ionic bond, 1 covalent bond, 2 complementary but inert, 3 active non-complementary, -1 other."""
    p = digit(bu, ku); q = digit(bv, kv)
    au = active(bu, ku); av = active(bv, kv)
    if p ^ q == 3:
        if au and av:
            return 0 if (p == 0 or p == 3) else 1
        return 2
    if au and av:
        return 3
    return -1


@njit(cache=True)
def face_census(O, M, L):
    out = np.zeros(4, np.int64)
    for y in range(L):
        for x in range(L):
            s = y * L + x
            if O[s] == 0:
                continue
            r = y * L + (x + 1) % L
            if O[r]:
                c = _cls(M[s], 1, M[r], 0)
                if c >= 0: out[c] += 1
                c = _cls(M[s], 2, M[r], 3)
                if c >= 0: out[c] += 1
            d = ((y + 1) % L) * L + x
            if O[d]:
                c = _cls(M[s], 3, M[d], 0)
                if c >= 0: out[c] += 1
                c = _cls(M[s], 2, M[d], 1)
                if c >= 0: out[c] += 1
    return out


def shuffled_census(O, M, L, rng, n=10):
    occ = np.nonzero(O)[0]
    tot = np.zeros(4)
    for _ in range(n):
        M2 = M.copy()
        b = M[occ][rng.permutation(len(occ))].astype(np.int64)
        r = rng.integers(0, 4, len(occ))
        for k in range(1, 4):
            m = r == k
            for _ in range(k):
                b[m] = ((b[m] >> 2) | ((b[m] & 3) << 6)) & 0xFF
        M2[occ] = b.astype(np.uint8)
        tot += face_census(O, M2, L)
    return tot / n
