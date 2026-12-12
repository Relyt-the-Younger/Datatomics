"""C2 chemistry: square Datatoms (Tyler's 2x2 atoms) with valence. See results/C2_PREREGISTRATION.md.

Particles live on a P x P torus (P = 2L). An atom is a 2x2 block of particles at corners
k = 0 TL, 1 TR, 2 BR, 3 BL (clockwise); corner k holds bit pair k of the byte (pair 0 = bits 7-6).
Internal edge e joins corners e and e+1 (mod 4). External contacts are particle edges between
different atoms. Bonds need complementary particles (XOR == 3): 00-11 ionic Ei, 01-10 covalent Ec.
Valence (arm V and N): a particle holds at most 2 bonds, internal and external together.

Implementation details fixed here (consistent with the pre-registration):
* an internal swap needs the edge unbonded and both particles free of external bonds; any other
  internal bond of the swapped particles that is no longer complementary breaks with the swap;
* 01<->10 isomerisation and cross-atom particle exchange need the particles to have no bonds at all
  (C1's "free face" rule, where a face was a whole particle).
"""
import numpy as np
from numba import njit

DX = np.array([0, 1, 1, 0], np.int64)   # corner offsets
DY = np.array([0, 0, 1, 1], np.int64)
MDX = np.array([0, 1, 0, -1], np.int64)  # motion N E S W
MDY = np.array([-1, 0, 1, 0], np.int64)


@njit(cache=True, inline='always')
def pface(b, k):
    return (b >> (6 - 2 * k)) & 3


@njit(cache=True, inline='always')
def pset(b, k, p):
    sh = 6 - 2 * k
    return (b & ~(3 << sh) & 0xFF) | (p << sh)


@njit(cache=True)
def seed_rng_c2(s):
    np.random.seed(s)


@njit(cache=True, inline='always')
def n_ext(c, P, EBE, EBS):
    x = c % P; y = c // P
    w = y * P + (x - 1) % P; n = ((y - 1) % P) * P + x
    return (EBE[c] > 0) + (EBS[c] > 0) + (EBE[w] > 0) + (EBS[n] > 0)


@njit(cache=True, inline='always')
def n_int(IB, a, k):
    return (IB[a, k] > 0) + (IB[a, (k + 3) % 4] > 0)


@njit(cache=True, inline='always')
def cell_of(AX, AY, a, k, P):
    return ((AY[a] + DY[k]) % P) * P + (AX[a] + DX[k]) % P


@njit(cache=True, inline='always')
def bond_e(p, q, Ei, Ec):
    if p ^ q != 3:
        return 0.0
    return Ei if (p == 0 or p == 3) else Ec


@njit(cache=True)
def _find(par, i):
    while par[i] != i:
        par[i] = par[par[i]]
        i = par[i]
    return i


@njit(cache=True)
def clusters2(A, EBE, EBS, P, nA):
    par = np.arange(nA)
    for c in range(P * P):
        if A[c] < 0:
            continue
        x = c % P; y = c // P
        if EBE[c] > 0:
            ra = _find(par, A[c]); rb = _find(par, A[y * P + (x + 1) % P])
            if ra != rb:
                par[ra] = rb
        if EBS[c] > 0:
            ra = _find(par, A[c]); rb = _find(par, A[((y + 1) % P) * P + x])
            if ra != rb:
                par[ra] = rb
    root = np.empty(nA, np.int64)
    for a in range(nA):
        root[a] = _find(par, a)
    return root


@njit(cache=True)
def epoch_c2(A, K, EBE, EBS, AX, AY, B, IB, P, T, Ei, Ec, valence, specific, f_null, E_null,
             p_rot, r_pair, swaps, stats):
    """stats: formed_int, formed_ext, broken, moved, rotations, swaps, isomerisations, exchanges."""
    nA = B.shape[0]
    N = P * P
    vmax = 2 if valence else 99
    # 1a. internal bonds
    for a in np.random.permutation(nA):
        for e in range(4):
            if IB[a, e] > 0:
                continue
            k1 = e; k2 = (e + 1) % 4
            en = bond_e(pface(B[a], k1), pface(B[a], k2), Ei, Ec)
            if en == 0.0:
                continue
            c1 = cell_of(AX, AY, a, k1, P); c2 = cell_of(AX, AY, a, k2, P)
            if n_int(IB, a, k1) + n_ext(c1, P, EBE, EBS) >= vmax:
                continue
            if n_int(IB, a, k2) + n_ext(c2, P, EBE, EBS) >= vmax:
                continue
            IB[a, e] = en; stats[0] += 1
    # 1b. external bonds
    for c in np.random.permutation(N):
        a = A[c]
        if a < 0:
            continue
        x = c % P; y = c // P
        for d in range(2):
            if d == 0:
                t = y * P + (x + 1) % P
                if EBE[c] > 0:
                    continue
            else:
                t = ((y + 1) % P) * P + x
                if EBS[c] > 0:
                    continue
            b2 = A[t]
            if b2 < 0 or b2 == a:
                continue
            p = pface(B[a], K[c]); q = pface(B[b2], K[t])
            if specific:
                en = bond_e(p, q, Ei, Ec)
            else:
                en = E_null if np.random.random() < f_null else 0.0
            if en == 0.0:
                continue
            if n_int(IB, a, K[c]) + n_ext(c, P, EBE, EBS) >= vmax:
                continue
            if n_int(IB, b2, K[t]) + n_ext(t, P, EBE, EBS) >= vmax:
                continue
            if d == 0:
                EBE[c] = en
            else:
                EBS[c] = en
            stats[1] += 1
    # 2. heat
    for c in range(N):
        if EBE[c] > 0 and np.random.random() < np.exp(-EBE[c] / T):
            EBE[c] = 0.0; stats[2] += 1
        if EBS[c] > 0 and np.random.random() < np.exp(-EBS[c] / T):
            EBS[c] = 0.0; stats[2] += 1
    for a in range(nA):
        for e in range(4):
            if IB[a, e] > 0 and np.random.random() < np.exp(-IB[a, e] / T):
                IB[a, e] = 0.0; stats[2] += 1
    # 3. per-atom pair-level events and rotation
    for a in np.random.permutation(nA):
        cs = np.empty(4, np.int64)
        ext = np.empty(4, np.int64)
        tot_ext = 0
        for k in range(4):
            cs[k] = cell_of(AX, AY, a, k, P)
            ext[k] = n_ext(cs[k], P, EBE, EBS)
            tot_ext += ext[k]
        # internal swap across an unbonded edge
        for e in range(4):
            k1 = e; k2 = (e + 1) % 4
            if IB[a, e] > 0 or ext[k1] > 0 or ext[k2] > 0:
                continue
            if np.random.random() >= r_pair:
                continue
            p1 = pface(B[a], k1); p2 = pface(B[a], k2)
            b = pset(pset(B[a], k1, p2), k2, p1)
            B[a] = b
            # the other internal edges of the moved particles: keep only if still complementary
            e0 = (e + 3) % 4; e2 = (e + 1) % 4
            if IB[a, e0] > 0 and bond_e(pface(b, e0), pface(b, (e0 + 1) % 4), Ei, Ec) == 0.0:
                IB[a, e0] = 0.0
            elif IB[a, e0] > 0:
                IB[a, e0] = bond_e(pface(b, e0), pface(b, (e0 + 1) % 4), Ei, Ec)
            if IB[a, e2] > 0 and bond_e(pface(b, e2), pface(b, (e2 + 1) % 4), Ei, Ec) == 0.0:
                IB[a, e2] = 0.0
            elif IB[a, e2] > 0:
                IB[a, e2] = bond_e(pface(b, e2), pface(b, (e2 + 1) % 4), Ei, Ec)
            swaps[a] += 1; stats[5] += 1
        # isomerisation 01 <-> 10 on a particle with no bonds
        for k in range(4):
            if ext[k] > 0 or n_int(IB, a, k) > 0:
                continue
            p = pface(B[a], k)
            if (p == 1 or p == 2) and np.random.random() < r_pair:
                B[a] = pset(B[a], k, 3 - p); stats[6] += 1
        # exchange with a particle of a neighbouring atom (E and S contacts), both bond-free
        for k in range(4):
            c = cs[k]
            if ext[k] > 0 or n_int(IB, a, k) > 0:
                continue
            x = c % P; y = c // P
            for d in range(2):
                t = y * P + (x + 1) % P if d == 0 else ((y + 1) % P) * P + x
                b2 = A[t]
                if b2 < 0 or b2 == a or np.random.random() >= r_pair:
                    continue
                kt = K[t]
                if n_ext(t, P, EBE, EBS) > 0 or n_int(IB, b2, kt) > 0:
                    continue
                p = pface(B[a], k); q = pface(B[b2], kt)
                B[a] = pset(B[a], k, q); B[b2] = pset(B[b2], kt, p)
                stats[7] += 1
                break
        # rotation of an atom with no external bonds (internal bonds turn with it)
        if tot_ext == 0 and np.random.random() < p_rot:
            b = B[a]
            if np.random.random() < 0.5:   # clockwise: corner k -> k+1
                B[a] = ((b >> 2) | ((b & 3) << 6)) & 0xFF
                last = IB[a, 3]
                for e in range(3, 0, -1):
                    IB[a, e] = IB[a, e - 1]
                IB[a, 0] = last
            else:
                B[a] = ((b << 2) & 0xFF) | (b >> 6)
                first = IB[a, 0]
                for e in range(3):
                    IB[a, e] = IB[a, e + 1]
                IB[a, 3] = first
            stats[4] += 1
    # 4. cluster motion (one particle cell)
    root = clusters2(A, EBE, EBS, P, nA)
    order = np.argsort(root)
    starts = np.full(nA, -1, np.int64)
    counts = np.zeros(nA, np.int64)
    for i in range(nA):
        r = root[order[i]]
        if starts[r] < 0:
            starts[r] = i
        counts[r] += 1
    roots = np.where(counts > 0)[0]
    perm = np.random.permutation(len(roots))
    for pi in range(len(roots)):
        r = roots[perm[pi]]
        n = counts[r]
        if np.random.random() >= 1.0 / n:
            continue
        d = np.random.randint(0, 4)
        ok = True
        for j in range(n):
            a = order[starts[r] + j]
            for k in range(4):
                c = cell_of(AX, AY, a, k, P)
                t = ((c // P + MDY[d]) % P) * P + (c % P + MDX[d]) % P
                if A[t] >= 0 and root[A[t]] != r:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        m = 4 * n
        oldc = np.empty(m, np.int64); be = np.empty(m); bs = np.empty(m)
        idx = 0
        for j in range(n):
            a = order[starts[r] + j]
            for k in range(4):
                c = cell_of(AX, AY, a, k, P)
                oldc[idx] = c; be[idx] = EBE[c]; bs[idx] = EBS[c]
                A[c] = -1; K[c] = -1; EBE[c] = 0.0; EBS[c] = 0.0
                idx += 1
        idx = 0
        for j in range(n):
            a = order[starts[r] + j]
            AX[a] = (AX[a] + MDX[d]) % P; AY[a] = (AY[a] + MDY[d]) % P
            for k in range(4):
                c = cell_of(AX, AY, a, k, P)
                A[c] = a; K[c] = k; EBE[c] = be[idx]; EBS[c] = bs[idx]
                idx += 1
        stats[3] += 1


class Chem2:
    def __init__(self, L=64, density=0.5, T=0.6, Ei=2.0, Ec=1.0, arm='V', p_rot=0.5, r_pair=1e-3,
                 seed=0):
        assert arm in ('V', 'G', 'N')
        self.params = dict(L=L, density=density, T=T, Ei=Ei, Ec=Ec, arm=arm, p_rot=p_rot,
                           r_pair=r_pair, seed=seed, physics='chem-C2')
        rng = np.random.default_rng(seed)
        P = 2 * L
        self.P = P
        sites = np.where(rng.random(L * L) < density)[0]
        nA = len(sites)
        self.B = rng.integers(0, 256, nA).astype(np.int64)
        self.AX = (2 * (sites % L)).astype(np.int64)
        self.AY = (2 * (sites // L)).astype(np.int64)
        self.IB = np.zeros((nA, 4))
        self.A = np.full(P * P, -1, np.int64); self.K = np.full(P * P, -1, np.int64)
        for a in range(nA):
            for k in range(4):
                c = ((self.AY[a] + DY[k]) % P) * P + (self.AX[a] + DX[k]) % P
                self.A[c] = a; self.K[c] = k
        self.EBE = np.zeros(P * P); self.EBS = np.zeros(P * P)
        self.swaps = np.zeros(nA, np.int64)
        g = self.B
        fr = np.array([((g[:, None] >> np.array([6, 4, 2, 0])) & 3 == p).mean() for p in range(4)])
        ion = 2 * fr[0] * fr[3]; cov = 2 * fr[1] * fr[2]
        self.f_null = float(ion + cov)
        self.E_null = float((ion * Ei + cov * Ec) / (ion + cov))
        self.valence = arm in ('V', 'N')
        self.specific = arm != 'N'
        seed_rng_c2(np.int64(seed) + 1)
        self.stats = np.zeros(8, np.int64)

    def step(self):
        p = self.params
        self.stats[:] = 0
        epoch_c2(self.A, self.K, self.EBE, self.EBS, self.AX, self.AY, self.B, self.IB, self.P,
                 float(p['T']), float(p['Ei']), float(p['Ec']), self.valence, self.specific,
                 self.f_null, self.E_null, float(p['p_rot']), float(p['r_pair']), self.swaps,
                 self.stats)
        return self.stats.copy()

    def ext_bonds(self):
        """dict frozenset(atom a, atom b) -> number of external bonds between them; plus list of energies."""
        P = self.P
        out = {}; ens = []
        for arr, dx, dy in ((self.EBE, 1, 0), (self.EBS, 0, 1)):
            for c in np.where(arr > 0)[0]:
                x, y = c % P, c // P
                t = ((y + dy) % P) * P + (x + dx) % P
                key = frozenset((int(self.A[c]), int(self.A[t])))
                out[key] = out.get(key, 0) + 1
                ens.append(float(arr[c]))
        return out, ens

    def free_valence(self):
        """per-particle used bonds, shape (nA, 4)."""
        P = self.P
        used = np.zeros((len(self.B), 4), np.int64)
        for a in range(len(self.B)):
            for k in range(4):
                c = ((self.AY[a] + DY[k]) % P) * P + (self.AX[a] + DX[k]) % P
                x, y = c % P, c // P
                w = y * P + (x - 1) % P; n = ((y - 1) % P) * P + x
                used[a, k] = (int(self.IB[a, k] > 0) + int(self.IB[a, (k + 3) % 4] > 0)
                              + int(self.EBE[c] > 0) + int(self.EBS[c] > 0) + int(self.EBE[w] > 0)
                              + int(self.EBS[n] > 0))
        return used
