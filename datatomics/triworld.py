"""Triangle world (T1): 3-bit triangular digitons on a triangular lattice, reversible and local.
See results/T1_PREREGISTRATION.md and the mechanics dossier.

Lattice: an L x L torus of square cells, each cut by a diagonal into an UP and a DOWN triangle, which
gives a triangular lattice (six triangles meet at every vertex). Vertex (i, j) is the cell corner.
  up(x, y)   corners c0 = (x, y),     c1 = (x+1, y), c2 = (x, y+1)
  down(x, y) corners c0 = (x+1, y+1), c1 = (x, y+1), c2 = (x+1, y)
A triangle site holds nothing (0) or one digiton (1 + p, p = 3 bits, bit c on corner c).

Force rule (Tyler's corner rule): wherever bits meet at a vertex, opposite bits attract and matching
bits repel, one unit per pair. Summed over a vertex this is (n - q^2) / 2 with q = zeros - ones there,
and n (total bits) is conserved, so the energy is U = sum over vertices of q^2: every vertex wants to
be neutral. Field quanta pay 2 per unit of U.

Moves (involutions, gated and paid exactly as revworld, heat conduction on): swap the block's two
columns of cells, swap its two rows, turn every digiton's bits one corner (J/K pair-swaps), and FLIP:
one digiton rolls across a shared edge into the neighbouring (oppositely pointing) site, mirrored
across that edge, trading places with whatever was there.
"""
import numpy as np
from numba import njit

from datatomics.revworld import field_half


@njit(cache=True, inline='always')
def cbit(v, c):
    return ((v - 1) >> c) & 1


@njit(cache=True, inline='always')
def rot(v):
    if v == 0:
        return 0
    p = v - 1
    return (((p << 1) | (p >> 2)) & 7) + 1


@njit(cache=True, inline='always')
def rotb(v):
    if v == 0:
        return 0
    p = v - 1
    return (((p >> 1) | (p << 2)) & 7) + 1


@njit(cache=True)
def orbit_info(v):
    if v == 0:
        return 1, 0
    r1 = rot(v)
    if r1 == v:
        return 1, 0
    r2 = rot(r1)
    m = v
    if r1 < m: m = r1
    if r2 < m: m = r2
    x = m
    for i in range(3):
        if x == v:
            return 3, i
        x = rot(x)
    return 3, 0


@njit(cache=True)
def turn_J(v):
    """Pairs orbit positions 0<->1; position 2 fixed."""
    size, i = orbit_info(v)
    if size == 1 or i == 2:
        return v
    return rot(v) if i == 0 else rotb(v)


@njit(cache=True)
def turn_K(v):
    """Pairs orbit positions 1<->2; position 0 fixed."""
    size, i = orbit_info(v)
    if size == 1 or i == 0:
        return v
    return rot(v) if i == 1 else rotb(v)


@njit(cache=True, inline='always')
def swapc(v, i, j):
    if v == 0:
        return 0
    p = v - 1
    bi = (p >> i) & 1; bj = (p >> j) & 1
    if bi != bj:
        p ^= (1 << i) | (1 << j)
    return p + 1


@njit(cache=True, inline='always')
def qv(v, c):
    if v == 0:
        return 0
    return 1 if cbit(v, c) == 0 else -1


@njit(cache=True)
def vertex_q(UP, DN, L, i, j):
    im = (i - 1) % L; jm = (j - 1) % L
    q = qv(UP[j * L + i], 0) + qv(UP[j * L + im], 1) + qv(UP[jm * L + i], 2)
    q += qv(DN[jm * L + im], 0) + qv(DN[jm * L + i], 1) + qv(DN[j * L + im], 2)
    return q


@njit(cache=True)
def total_U(UP, DN, L):
    u = 0
    for j in range(L):
        for i in range(L):
            q = vertex_q(UP, DN, L, i, j)
            u += q * q
    return u


@njit(cache=True)
def block_U(UP, DN, L, x0, y0):
    u = 0
    for dj in range(3):
        for di in range(3):
            q = vertex_q(UP, DN, L, (x0 + di) % L, (y0 + dj) % L)
            u += q * q
    return u


# ---------------------------------------------------------------- edge-contact rule (T2)

@njit(cache=True, inline='always')
def contact(u, cu, d, cd):
    """+1 matching bits, -1 opposite, 0 if either site empty."""
    if u == 0 or d == 0:
        return 0
    return 1 if cbit(u, cu) == cbit(d, cd) else -1


@njit(cache=True, inline='always')
def edges_of_up(UP, DN, L, x, y):
    """Energy of the three edges of up(x, y)."""
    u = UP[y * L + x]
    if u == 0:
        return 0
    xm = (x - 1) % L; ym = (y - 1) % L
    d0 = DN[y * L + x]; d1 = DN[y * L + xm]; d2 = DN[ym * L + x]
    return (contact(u, 1, d0, 2) + contact(u, 2, d0, 1) +
            contact(u, 0, d1, 2) + contact(u, 2, d1, 0) +
            contact(u, 0, d2, 1) + contact(u, 1, d2, 0))


@njit(cache=True)
def total_U_edge(UP, DN, L):
    e = 0
    for y in range(L):
        for x in range(L):
            e += edges_of_up(UP, DN, L, x, y)
    return e


@njit(cache=True)
def block_U_edge(UP, DN, L, x0, y0):
    e = 0
    for dy in range(2):
        for dx in range(2):
            e += edges_of_up(UP, DN, L, (x0 + dx) % L, (y0 + dy) % L)
    x2 = (x0 + 2) % L; y2 = (y0 + 2) % L
    for dy in range(2):          # up(x0+2, y) with down(x0+1, y): vertical edge
        y = (y0 + dy) % L
        u = UP[y * L + x2]; d = DN[y * L + (x0 + 1) % L]
        e += contact(u, 0, d, 2) + contact(u, 2, d, 0)
    for dx in range(2):          # up(x, y0+2) with down(x, y0+1): horizontal edge
        x = (x0 + dx) % L
        u = UP[y2 * L + x]; d = DN[((y0 + 1) % L) * L + x]
        e += contact(u, 0, d, 1) + contact(u, 1, d, 0)
    return e


# ---------------------------------------------------------------- strong-core arm (T3, Tyler's idea)

@njit(cache=True)
def core_term(UP, DN, L, i, j):
    """At a vertex where all six triangles are filled, the 9 non-adjacent corner pairs (point contacts
    across the core) interact: +1 matching, -1 opposite. Zero unless the vertex is full."""
    im = (i - 1) % L; jm = (j - 1) % L
    v0 = UP[j * L + i]; v1 = DN[j * L + im]; v2 = UP[j * L + im]
    v3 = DN[jm * L + im]; v4 = UP[jm * L + i]; v5 = DN[jm * L + i]
    if v0 == 0 or v1 == 0 or v2 == 0 or v3 == 0 or v4 == 0 or v5 == 0:
        return 0
    b = np.empty(6, np.int64)
    b[0] = cbit(v0, 0); b[1] = cbit(v1, 2); b[2] = cbit(v2, 1)
    b[3] = cbit(v3, 0); b[4] = cbit(v4, 2); b[5] = cbit(v5, 1)
    e = 0
    for k in range(6):
        e += 1 if b[k] == b[(k + 2) % 6] else -1
    for k in range(3):
        e += 1 if b[k] == b[k + 3] else -1
    return e


@njit(cache=True)
def total_U_core(UP, DN, L, w):
    e = total_U_edge(UP, DN, L)
    for j in range(L):
        for i in range(L):
            e += w * core_term(UP, DN, L, i, j)
    return e


@njit(cache=True)
def block_U_core(UP, DN, L, x0, y0, w):
    e = block_U_edge(UP, DN, L, x0, y0)
    for dj in range(3):
        for di in range(3):
            e += w * core_term(UP, DN, L, (x0 + di) % L, (y0 + dj) % L)
    return e


# ---------------------------------------------------------------- saturating rims (T4)
# A vertex is a CLOSED CORE when all six triangles around it are filled and its six centre bits are
# neutral (q = 0). m(t) = number of closed cores among triangle t's corners. An edge contact counts only
# if neither triangle touches a closed core, or one of the edge's two endpoints is itself a closed core
# (the edge is inside that ring). So a closed ring's rim stops binding outward. Each triangle in more than
# one closed core pays SAT_LAMBDA per extra core (a bit can serve only one core).

SAT_LAMBDA = 1


@njit(cache=True, inline='always')
def closed(UP, DN, L, i, j):
    i %= L; j %= L
    im = (i - 1) % L; jm = (j - 1) % L
    if (UP[j * L + i] == 0 or DN[j * L + im] == 0 or UP[j * L + im] == 0 or DN[jm * L + im] == 0
            or UP[jm * L + i] == 0 or DN[jm * L + i] == 0):
        return 0
    return 1 if vertex_q(UP, DN, L, i, j) == 0 else 0


@njit(cache=True)
def _closed_window(UP, DN, L, x0, y0, n, off):
    """C[j, i] = closed(x0 + i - off, y0 + j - off) for i, j < n."""
    C = np.zeros((n, n), np.int64)
    for j in range(n):
        for i in range(n):
            C[j, i] = closed(UP, DN, L, x0 + i - off, y0 + j - off)
    return C


@njit(cache=True, inline='always')
def _sat_cell_c(UP, DN, L, x, y, C, cx, cy):
    """sat energy of cell (x, y); C indexed so that vertex (x + a, y + b) is C[cy + b, cx + a]."""
    x %= L; y %= L
    e = 0
    u = UP[y * L + x]
    d = DN[y * L + x]
    c00 = C[cy, cx]; c10 = C[cy, cx + 1]; c01 = C[cy + 1, cx]; c11 = C[cy + 1, cx + 1]
    if u != 0:
        xm = (x - 1) % L; ym = (y - 1) % L
        mu = c00 + c10 + c01
        if mu > 1:
            e += SAT_LAMBDA * (mu - 1)
        d1 = DN[y * L + xm]; d2 = DN[ym * L + x]
        c = contact(u, 1, d, 2) + contact(u, 2, d, 1)            # down(x, y); points (x+1,y), (x,y+1)
        if c != 0:
            if (mu == 0 and c11 + c01 + c10 == 0) or c10 or c01:
                e += c
        c = contact(u, 0, d1, 2) + contact(u, 2, d1, 0)          # down(x-1, y); points (x,y), (x,y+1)
        if c != 0:
            md = C[cy + 1, cx] + C[cy + 1, cx - 1] + C[cy, cx]
            if (mu == 0 and md == 0) or c00 or c01:
                e += c
        c = contact(u, 0, d2, 1) + contact(u, 1, d2, 0)          # down(x, y-1); points (x,y), (x+1,y)
        if c != 0:
            md = C[cy, cx + 1] + C[cy, cx] + C[cy - 1, cx + 1]
            if (mu == 0 and md == 0) or c00 or c10:
                e += c
    if d != 0:
        md = c11 + c01 + c10
        if md > 1:
            e += SAT_LAMBDA * (md - 1)
    return e


@njit(cache=True)
def total_U_sat(UP, DN, L, w):
    C = _closed_window(UP, DN, L, 0, 0, L + 2, 1)        # vertex (a, b) -> C[b + 1, a + 1], a, b in -1..L
    e = 0
    for y in range(L):
        for x in range(L):
            e += _sat_cell_c(UP, DN, L, x, y, C, x + 1, y + 1)
            if w:
                e += w * core_term(UP, DN, L, x, y)
    return e


@njit(cache=True)
def block_U_sat(UP, DN, L, x0, y0, w):
    """Every term a move in the 2x2 block at (x0, y0) can change lies in this 6x6 window of cells."""
    C = _closed_window(UP, DN, L, x0, y0, 9, 3)          # vertices x0-3 .. x0+5
    e = 0
    for dy in range(-2, 4):
        for dx in range(-2, 4):
            e += _sat_cell_c(UP, DN, L, x0 + dx, y0 + dy, C, dx + 3, dy + 3)
    if w:
        for dj in range(3):
            for di in range(3):
                e += w * core_term(UP, DN, L, (x0 + di) % L, (y0 + dj) % L)
    return e


# ---------------------------------------------------------------- tunable rules for the rule-creep sweep (RC1)
# prm = [w_core, lam_overlap, need_neutral, rim_switch]. rule 'gen' (force 7) with prm (3, 1, 1, 1) is
# exactly 'satcore'; (0, 1, 1, 1) is exactly 'sat'. rule 'pair' (force 8) is the bedrock candidate: at every
# vertex each bit pairs with at most one opposite bit, so U = sum over vertices of |q| (q = zeros - ones);
# the number of opposite pairs that can form at a vertex is min(zeros, ones) = (n - |q|) / 2.


@njit(cache=True, inline='always')
def closed_g(UP, DN, L, i, j, need_neutral):
    i %= L; j %= L
    im = (i - 1) % L; jm = (j - 1) % L
    if (UP[j * L + i] == 0 or DN[j * L + im] == 0 or UP[j * L + im] == 0 or DN[jm * L + im] == 0
            or UP[jm * L + i] == 0 or DN[jm * L + i] == 0):
        return 0
    if need_neutral == 0:
        return 1
    return 1 if vertex_q(UP, DN, L, i, j) == 0 else 0


@njit(cache=True)
def _closed_window_g(UP, DN, L, x0, y0, n, off, need_neutral):
    C = np.zeros((n, n), np.int64)
    for j in range(n):
        for i in range(n):
            C[j, i] = closed_g(UP, DN, L, x0 + i - off, y0 + j - off, need_neutral)
    return C


@njit(cache=True, inline='always')
def _gen_cell_c(UP, DN, L, x, y, C, cx, cy, lam, rim):
    x %= L; y %= L
    e = 0
    u = UP[y * L + x]
    d = DN[y * L + x]
    c00 = C[cy, cx]; c10 = C[cy, cx + 1]; c01 = C[cy + 1, cx]; c11 = C[cy + 1, cx + 1]
    if u != 0:
        xm = (x - 1) % L; ym = (y - 1) % L
        mu = c00 + c10 + c01
        if mu > 1:
            e += lam * (mu - 1)
        d1 = DN[y * L + xm]; d2 = DN[ym * L + x]
        c = contact(u, 1, d, 2) + contact(u, 2, d, 1)
        if c != 0:
            if rim == 0 or (mu == 0 and c11 + c01 + c10 == 0) or c10 or c01:
                e += c
        c = contact(u, 0, d1, 2) + contact(u, 2, d1, 0)
        if c != 0:
            md = C[cy + 1, cx] + C[cy + 1, cx - 1] + C[cy, cx]
            if rim == 0 or (mu == 0 and md == 0) or c00 or c01:
                e += c
        c = contact(u, 0, d2, 1) + contact(u, 1, d2, 0)
        if c != 0:
            md = C[cy, cx + 1] + C[cy, cx] + C[cy - 1, cx + 1]
            if rim == 0 or (mu == 0 and md == 0) or c00 or c10:
                e += c
    if d != 0:
        md = c11 + c01 + c10
        if md > 1:
            e += lam * (md - 1)
    return e


@njit(cache=True)
def total_U_gen(UP, DN, L, prm):
    C = _closed_window_g(UP, DN, L, 0, 0, L + 2, 1, prm[2])
    e = 0
    for y in range(L):
        for x in range(L):
            e += _gen_cell_c(UP, DN, L, x, y, C, x + 1, y + 1, prm[1], prm[3])
            if prm[0]:
                e += prm[0] * core_term(UP, DN, L, x, y)
    return e


@njit(cache=True)
def block_U_gen(UP, DN, L, x0, y0, prm):
    C = _closed_window_g(UP, DN, L, x0, y0, 9, 3, prm[2])
    e = 0
    for dy in range(-2, 4):
        for dx in range(-2, 4):
            e += _gen_cell_c(UP, DN, L, x0 + dx, y0 + dy, C, dx + 3, dy + 3, prm[1], prm[3])
    if prm[0]:
        for dj in range(3):
            for di in range(3):
                e += prm[0] * core_term(UP, DN, L, (x0 + di) % L, (y0 + dj) % L)
    return e


@njit(cache=True)
def total_U_pair(UP, DN, L):
    u = 0
    for j in range(L):
        for i in range(L):
            q = vertex_q(UP, DN, L, i, j)
            u += q if q > 0 else -q
    return u


@njit(cache=True)
def block_U_pair(UP, DN, L, x0, y0):
    u = 0
    for dj in range(3):
        for di in range(3):
            q = vertex_q(UP, DN, L, (x0 + di) % L, (y0 + dj) % L)
            u += q if q > 0 else -q
    return u


# ---------------------------------------------------------------- bedrock pairing + strong core (RC2)
# 'paircore' (force 9): U = sum_v |q_v| + w * sum over FULL vertices of (|q_v| - 6) / 2, i.e. pairing as in
# 'pair', and each opposite pair that forms at a six-way point counts (1 + w) times. prm[0] = w.


@njit(cache=True, inline='always')
def _paircore_v(UP, DN, L, i, j, w):
    q = vertex_q(UP, DN, L, i, j)
    a = q if q > 0 else -q
    if w and closed_g(UP, DN, L, i, j, 0):
        a += w * (a - 6) // 2
    return a


@njit(cache=True)
def total_U_paircore(UP, DN, L, w):
    u = 0
    for j in range(L):
        for i in range(L):
            u += _paircore_v(UP, DN, L, i, j, w)
    return u


@njit(cache=True)
def block_U_paircore(UP, DN, L, x0, y0, w):
    u = 0
    for dj in range(3):
        for di in range(3):
            u += _paircore_v(UP, DN, L, (x0 + di) % L, (y0 + dj) % L, w)
    return u


@njit(cache=True)
def _block_move(UP, DN, O, F, L, x0, y0, t, force, stats, prm):
    """stats: accepted, refused, quanta exchanged, flips accepted."""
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
    ua = UP[a]; ub = UP[b]; uc = UP[c]; ud = UP[d]
    da = DN[a]; db = DN[b]; dc = DN[c]; dd = DN[d]
    u0 = 0
    if force == 1:
        u0 = block_U(UP, DN, L, x0, y0)
    elif force == 2:
        u0 = block_U_edge(UP, DN, L, x0, y0)
    elif force == 3 or force == 4:
        u0 = block_U_core(UP, DN, L, x0, y0, 1 if force == 3 else 3)
    elif force == 5 or force == 6:
        u0 = block_U_sat(UP, DN, L, x0, y0, 0 if force == 5 else 3)
    elif force == 7:
        u0 = block_U_gen(UP, DN, L, x0, y0, prm)
    elif force == 8:
        u0 = block_U_pair(UP, DN, L, x0, y0)
    elif force == 9:
        u0 = block_U_paircore(UP, DN, L, x0, y0, prm[0])
    if move == 0:      # swap columns of cells (a<->b, d<->c)
        UP[a] = ub; UP[b] = ua; UP[d] = uc; UP[c] = ud
        DN[a] = db; DN[b] = da; DN[d] = dc; DN[c] = dd
    elif move == 1:    # swap rows (a<->d, b<->c)
        UP[a] = ud; UP[d] = ua; UP[b] = uc; UP[c] = ub
        DN[a] = dd; DN[d] = da; DN[b] = dc; DN[c] = db
    elif move == 2:
        useJ = (t // 2) % 2 == 0
        for s in (a, b, c, d):
            UP[s] = turn_J(UP[s]) if useJ else turn_K(UP[s])
            DN[s] = turn_J(DN[s]) if useJ else turn_K(DN[s])
    else:
        h = (t // 4) % 8
        if h < 4:          # diagonal edge inside cell
            s = a if h == 0 else (b if h == 1 else (c if h == 2 else d))
            u = UP[s]; w = DN[s]
            UP[s] = swapc(w, 1, 2); DN[s] = swapc(u, 1, 2)
        elif h < 6:        # vertical edge: down(x0, y) with up(x0+1, y)
            sd = a if h == 4 else d
            su = b if h == 4 else c
            w = DN[sd]; u = UP[su]
            UP[su] = swapc(w, 0, 2); DN[sd] = swapc(u, 0, 2)
        else:              # horizontal edge: down(x, y0) with up(x, y0+1)
            sd = a if h == 6 else b
            su = d if h == 6 else c
            w = DN[sd]; u = UP[su]
            UP[su] = swapc(w, 0, 1); DN[sd] = swapc(u, 0, 1)
    if (UP[a] == ua and UP[b] == ub and UP[c] == uc and UP[d] == ud and
            DN[a] == da and DN[b] == db and DN[c] == dc and DN[d] == dd):
        return
    if force:
        if force == 1:
            dU = block_U(UP, DN, L, x0, y0) - u0
        elif force == 2:
            dU = block_U_edge(UP, DN, L, x0, y0) - u0
        elif force == 3 or force == 4:
            dU = block_U_core(UP, DN, L, x0, y0, 1 if force == 3 else 3) - u0
        elif force == 5 or force == 6:
            dU = block_U_sat(UP, DN, L, x0, y0, 0 if force == 5 else 3) - u0
        elif force == 7:
            dU = block_U_gen(UP, DN, L, x0, y0, prm) - u0
        elif force == 8:
            dU = block_U_pair(UP, DN, L, x0, y0) - u0
        else:
            dU = block_U_paircore(UP, DN, L, x0, y0, prm[0]) - u0
        dN = -2 * dU                     # more neutral vertices release quanta
        if dN != 0:
            k = dN if dN > 0 else -dN
            ok = k // 2 <= 6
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
                UP[a] = ua; UP[b] = ub; UP[c] = uc; UP[d] = ud
                DN[a] = da; DN[b] = db; DN[c] = dc; DN[d] = dd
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
    for s in (a, b, c, d):
        O[s] = 1 if (UP[s] | DN[s]) else 0
    stats[0] += 1
    if move == 3:
        stats[3] += 1


@njit(cache=True)
def matter_half(UP, DN, O, F, L, t, force, inverse, stats, prm):
    p = t % 2
    nb = L // 2
    for j in range(4):
        col = 3 - j if inverse else j
        cx = col % 2; cy = col // 2
        nby = (nb - cy + 1) // 2; nbx = (nb - cx + 1) // 2
        for kby in range(nby):
            by = cy + 2 * (nby - 1 - kby if inverse else kby)
            y0 = (2 * by + p) % L
            for kbx in range(nbx):
                bx = cx + 2 * (nbx - 1 - kbx if inverse else kbx)
                x0 = (2 * bx + p) % L
                _block_move(UP, DN, O, F, L, x0, y0, t, force, stats, prm)


@njit(cache=True)
def run_ticks(UP, DN, O, F, L, t0, n, force, stats, inverse, prm):
    if not inverse:
        for t in range(t0, t0 + n):
            field_half(F, O, L, t, False, True)
            matter_half(UP, DN, O, F, L, t, force, False, stats, prm)
    else:
        for t in range(t0 - 1, t0 - n - 1, -1):
            matter_half(UP, DN, O, F, L, t, force, True, stats, prm)
            field_half(F, O, L, t, True, True)


class TWorld:
    def __init__(self, L, density=0.1, field=0.2, seed=0, force=True, rule='edge', prm=(0, 0, 0, 0)):
        """density: chance each triangle site holds a random digiton (8 bit patterns equally likely)."""
        assert L % 4 == 0
        self.L = L
        # 0 none, 1 corner, 2 edge, 3 edge + core point contacts (weight 1), 4 same with weight 3,
        # 5 edge with saturating rims, 6 saturating rims + core weight 3
        self.force = 0 if not force else {'corner': 1, 'edge': 2, 'core1': 3, 'core3': 4,
                                                'sat': 5, 'satcore': 6, 'gen': 7, 'pair': 8, 'lean': 7, 'paircore': 9}[rule]
        if rule == 'lean':      # satcore minus the two dead rules (RC1): any full core, no overlap cost
            prm = (3, 0, 0, 1)
        self.prm = np.array(prm, np.int64)
        rng = np.random.default_rng(seed)
        self.UP = np.where(rng.random(L * L) < density, rng.integers(1, 9, L * L), 0).astype(np.uint8)
        self.DN = np.where(rng.random(L * L) < density, rng.integers(1, 9, L * L), 0).astype(np.uint8)
        self.O = ((self.UP | self.DN) != 0).astype(np.uint8)
        self.F = np.zeros(L * L, np.uint8)
        for ch in range(4):
            self.F |= ((rng.random(L * L) < field).astype(np.uint8) << ch)
        self.t = 0
        self.stats = np.zeros(4, np.int64)

    def run(self, n):
        run_ticks(self.UP, self.DN, self.O, self.F, self.L, self.t, n, self.force, self.stats, False, self.prm)
        self.t += n

    def rewind(self, n):
        run_ticks(self.UP, self.DN, self.O, self.F, self.L, self.t, n, self.force, self.stats, True, self.prm)
        self.t -= n

    def snapshot(self):
        return (self.UP.copy(), self.DN.copy(), self.F.copy(), self.t)

    def same(self, s):
        return (s[3] == self.t and np.array_equal(s[0], self.UP) and np.array_equal(s[1], self.DN)
                and np.array_equal(s[2], self.F))

    def quanta(self):
        return int(sum(((self.F >> ch) & 1).sum() for ch in range(4)))

    def U(self):
        if self.force == 2:
            return int(total_U_edge(self.UP, self.DN, self.L))
        if self.force == 7:
            return int(total_U_gen(self.UP, self.DN, self.L, self.prm))
        if self.force == 8:
            return int(total_U_pair(self.UP, self.DN, self.L))
        if self.force == 9:
            return int(total_U_paircore(self.UP, self.DN, self.L, self.prm[0]))
        if self.force >= 5:
            return int(total_U_sat(self.UP, self.DN, self.L, 0 if self.force == 5 else 3))
        if self.force >= 3:
            return int(total_U_core(self.UP, self.DN, self.L, 1 if self.force == 3 else 3))
        return int(total_U(self.UP, self.DN, self.L))

    def energy(self):
        return self.quanta() + (2 * self.U() if self.force else 0)

    def kinds(self):
        """Counts of digitons by number of 1 bits (0..3), and number of up/down."""
        out = [0, 0, 0, 0]
        for arr in (self.UP, self.DN):
            v = arr[arr > 0].astype(np.int64) - 1
            ones = ((v >> 0) & 1) + ((v >> 1) & 1) + ((v >> 2) & 1)
            for k in range(4):
                out[k] += int((ones == k).sum())
        return out

    def ones(self):
        tot = 0
        for arr in (self.UP, self.DN):
            v = arr[arr > 0].astype(np.int64) - 1
            tot += int((((v >> 0) & 1) + ((v >> 1) & 1) + ((v >> 2) & 1)).sum())
        return tot

    def clusters(self):
        """Edge-connected clusters of filled triangles. Returns list of (kind key, size)."""
        L = self.L
        UP = self.UP; DN = self.DN
        seen_u = np.zeros(L * L, bool); seen_d = np.zeros(L * L, bool)
        out = []
        for s0 in range(L * L):
            for o0 in (0, 1):
                arr = UP if o0 == 0 else DN
                seen = seen_u if o0 == 0 else seen_d
                if arr[s0] == 0 or seen[s0]:
                    continue
                x0, y0 = s0 % L, s0 // L
                stack = [(x0, y0, o0, 0, 0)]
                seen[s0] = True
                members = []
                while stack:
                    x, y, o, ux, uy = stack.pop()
                    s = y * L + x
                    members.append((ux, uy, o, int((UP if o == 0 else DN)[s])))
                    if o == 0:
                        nbrs = [(x, y, 1, 0, 0), ((x - 1) % L, y, 1, -1, 0), (x, (y - 1) % L, 1, 0, -1)]
                    else:
                        nbrs = [(x, y, 0, 0, 0), ((x + 1) % L, y, 0, 1, 0), (x, (y + 1) % L, 0, 0, 1)]
                    for nx, ny, no, dx, dy in nbrs:
                        ns = ny * L + nx
                        a2 = UP if no == 0 else DN
                        sn = seen_u if no == 0 else seen_d
                        if a2[ns] and not sn[ns]:
                            sn[ns] = True
                            stack.append((nx, ny, no, ux + dx, uy + dy))
                mx = min(m[0] for m in members); my = min(m[1] for m in members)
                key = tuple(sorted((m[0] - mx, m[1] - my, m[2], m[3]) for m in members))
                out.append((key, len(members)))
        return out
