"""Hexagon-ring census for the triangle world (T3).

A ring = the six triangles around one lattice vertex (X, Y), in cyclic order
up(X,Y), down(X-1,Y), up(X-1,Y), down(X-1,Y-1), up(X,Y-1), down(X,Y-1).
An isolated ring is a ring whose six outer edge neighbours are all empty (a 6-cluster).
"""
from collections import Counter

import numpy as np

ONES = np.array([0, 0, 1, 1, 2, 1, 2, 2, 3], np.int64)       # v = 1 + bits; index 0 = empty (unused)


def sh(A, dx, dy):
    """B[Y, X] = A[Y+dy, X+dx] on the torus."""
    return np.roll(np.roll(A, -dy, axis=0), -dx, axis=1)


def members(U, D):
    """Six (L,L) arrays of digiton values around every vertex, cyclic order."""
    return [U, sh(D, -1, 0), sh(U, -1, 0), sh(D, -1, -1), sh(U, 0, -1), sh(D, 0, -1)]


def outers(U, D):
    return [sh(D, 0, 0), sh(U, -1, 1), sh(D, -2, 0), sh(U, -1, -1), sh(D, 0, -2), sh(U, 1, -1)]


def canon(seq):
    """Canonical cyclic sequence under rotation and reflection."""
    seq = tuple(seq)
    cands = []
    for s in (seq, seq[::-1]):
        for i in range(6):
            cands.append(s[i:] + s[:i])
    return min(cands)


def ring_census(w):
    L = w.L
    U = w.UP.reshape(L, L).astype(np.int64); D = w.DN.reshape(L, L).astype(np.int64)
    M = members(U, D)
    full = np.ones((L, L), bool)
    for m in M:
        full &= m > 0
    iso = full.copy()
    for o in outers(U, D):
        iso &= o == 0
    rings = []
    for Y, X in zip(*np.nonzero(iso)):
        seq = [int(ONES[m[Y, X]]) for m in M]
        rings.append((int(X), int(Y), tuple(sorted(seq)), canon(seq)))
    # share of filled triangles inside at least one full hexagon (sheet-ness)
    inU = np.zeros((L, L), bool); inD = np.zeros((L, L), bool)
    inU |= full; inD |= sh(full, 1, 0); inU |= sh(full, 1, 0); inD |= sh(full, 1, 1)
    inU |= sh(full, 0, 1); inD |= sh(full, 0, 1)
    filled = int((U > 0).sum() + (D > 0).sum())
    in_hex = int((inU & (U > 0)).sum() + (inD & (D > 0)).sum())
    return rings, int(full.sum()), in_hex / max(1, filled)


def ring_charge(comp):
    return sum(3 - 2 * k for k in comp)


def survival(r0, r1, L, rad=3):
    """Share of isolated rings in r0 with a same-composition isolated ring within rad later."""
    if not r0:
        return None
    by = {}
    for X, Y, comp, iso in r1:
        by.setdefault(comp, []).append((X, Y))
    ok = 0
    for X, Y, comp, iso in r0:
        for X2, Y2 in by.get(comp, []):
            dx = min((X - X2) % L, (X2 - X) % L); dy = min((Y - Y2) % L, (Y2 - Y) % L)
            if dx <= rad and dy <= rad:
                ok += 1
                break
    return ok / len(r0)


def expected_comp(kinds, n=6):
    """Multinomial probability of each sorted 6-composition given digiton ones-count shares."""
    from itertools import combinations_with_replacement
    from math import factorial
    p = np.array(kinds, float) / max(1, sum(kinds))
    out = {}
    for comp in combinations_with_replacement(range(4), n):
        c = Counter(comp)
        coef = factorial(n)
        for v in c.values():
            coef //= factorial(v)
        out[comp] = coef * float(np.prod([p[k] ** v for k, v in c.items()]))
    return out


def ring_detail(w):
    """Isolated rings with centre charge, rim charge and the raw 18-bit configuration.
    Charges are zeros - ones. Centre = the vertex all six share (vertex_q(X, Y))."""
    from datatomics.triworld import vertex_q
    L = w.L
    rings, _, _ = ring_census(w)
    U = w.UP.reshape(L, L); D = w.DN.reshape(L, L)
    out = []
    for X, Y, comp, iso in rings:
        qc = int(vertex_q(w.UP, w.DN, L, X, Y))
        rim = ring_charge(comp) - qc
        raw = (int(U[Y, X]), int(D[Y, (X - 1) % L]), int(U[Y, (X - 1) % L]), int(D[(Y - 1) % L, (X - 1) % L]),
               int(U[(Y - 1) % L, X]), int(D[(Y - 1) % L, X]))
        out.append(dict(X=X, Y=Y, comp=comp, coarse=(qc, rim), raw=raw))
    return out


def survival_by(r0, r1, L, field, rad=3):
    """Per-ring survival flags: same `field` value within rad cells later."""
    by = {}
    for r in r1:
        by.setdefault(r[field], []).append((r['X'], r['Y']))
    flags = []
    for r in r0:
        ok = False
        for X2, Y2 in by.get(r[field], []):
            dx = min((r['X'] - X2) % L, (X2 - r['X']) % L); dy = min((r['Y'] - Y2) % L, (Y2 - r['Y']) % L)
            if dx <= rad and dy <= rad:
                ok = True
                break
        flags.append(ok)
    return flags
