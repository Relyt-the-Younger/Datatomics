"""C1 chemistry (execution off): Datatoms on a lattice, bit-pair particles, face bonds.

See results/C1_PREREGISTRATION.md. Summary:
* Particles = bit pairs (quarks confined; no rule touches a single bit). 00 (+2), 11 (-2), 01, 10.
* Atom = byte = 4 particles at pair positions 0..3, which face N, E, S, W. Element = composition
  (n00, n01, n10, n11): 35 elements.
* Bond between facing particles p, q iff p ^ q == 3: 00-11 ionic (E_i), 01-10 covalent (E_c).
  Null rule: any facing pair bonds with probability f (the specific rule's chance for random
  particles, 1/4) and gets the specific rule's mean energy.
* Bonds break with probability exp(-E/T). Clusters (bond-connected) step with prob 1/size.
  Unbonded atoms rotate. Pair-level events: 01<->10 isomerisation on a free face, and exchange of
  facing particles across an unbonded contact. Bits and charge are conserved by every rule.
"""
import numpy as np
from numba import njit

DIRS = np.array([[0, -1], [1, 0], [0, 1], [-1, 0]], np.int64)   # N, E, S, W (dx, dy)


@njit(cache=True, inline='always')
def face(b, k):
    return (b >> (6 - 2 * k)) & 3


@njit(cache=True, inline='always')
def set_face(b, k, p):
    sh = 6 - 2 * k
    return (b & ~(3 << sh) & 0xFF) | (p << sh)


@njit(cache=True, inline='always')
def rot_cw(b):
    # particle on face k moves to face k+1: pair k -> pair k+1
    return ((b >> 2) | ((b & 3) << 6)) & 0xFF


@njit(cache=True, inline='always')
def rot_ccw(b):
    return ((b << 2) & 0xFF) | (b >> 6)


@njit(cache=True)
def seed_rng_c(s):
    np.random.seed(s)


@njit(cache=True)
def _find(par, i):
    while par[i] != i:
        par[i] = par[par[i]]
        i = par[i]
    return i


@njit(cache=True)
def clusters(G, BE, BS, L):
    """Union-find over bonds. Returns root index per site (-1 for empty)."""
    N = L * L
    par = np.arange(N)
    for s in range(N):
        if G[s] < 0:
            continue
        x = s % L; y = s // L
        if BE[s] > 0:
            a = _find(par, s); b = _find(par, y * L + (x + 1) % L)
            if a != b:
                par[a] = b
        if BS[s] > 0:
            a = _find(par, s); b = _find(par, ((y + 1) % L) * L + x)
            if a != b:
                par[a] = b
    root = np.full(N, -1, np.int64)
    for s in range(N):
        if G[s] >= 0:
            root[s] = _find(par, s)
    return root


@njit(cache=True)
def epoch_c(G, ID, BE, BS, L, T, Ei, Ec, specific, f_null, E_null, p_rot, r_pair, stats):
    """stats: formed, broken, moved_clusters, rotations, isomerisations, exchanges."""
    N = L * L
    # 1. bond formation on unbonded contacts (E and S of each site)
    for s in range(N):
        if G[s] < 0:
            continue
        x = s % L; y = s // L
        for d in range(2):
            if d == 0:
                t = y * L + (x + 1) % L
                if G[t] < 0 or BE[s] > 0:
                    continue
                p = face(G[s], 1); q = face(G[t], 3)
            else:
                t = ((y + 1) % L) * L + x
                if G[t] < 0 or BS[s] > 0:
                    continue
                p = face(G[s], 2); q = face(G[t], 0)
            e = 0.0
            if specific:
                if p ^ q == 3:
                    e = Ei if (p == 0 or p == 3) else Ec
            else:
                if np.random.random() < f_null:
                    e = E_null
            if e > 0:
                if d == 0:
                    BE[s] = e
                else:
                    BS[s] = e
                stats[0] += 1
    # 2. breaking by heat
    for s in range(N):
        if BE[s] > 0 and np.random.random() < np.exp(-BE[s] / T):
            BE[s] = 0.0; stats[1] += 1
        if BS[s] > 0 and np.random.random() < np.exp(-BS[s] / T):
            BS[s] = 0.0; stats[1] += 1
    # helper: is face k of site s bonded?
    # 3. pair-level events and rotation on free faces / free atoms
    for s in range(N):
        b = G[s]
        if b < 0:
            continue
        x = s % L; y = s // L
        sN = ((y - 1) % L) * L + x; sW = y * L + (x - 1) % L
        bonded = np.zeros(4, np.bool_)
        bonded[0] = BS[sN] > 0 and G[sN] >= 0
        bonded[1] = BE[s] > 0
        bonded[2] = BS[s] > 0
        bonded[3] = BE[sW] > 0 and G[sW] >= 0
        nb = bonded[0] or bonded[1] or bonded[2] or bonded[3]
        # isomerisation 01 <-> 10 on free faces
        for k in range(4):
            if bonded[k]:
                continue
            p = face(b, k)
            if (p == 1 or p == 2) and np.random.random() < r_pair:
                b = set_face(b, k, 3 - p)
                stats[4] += 1
        G[s] = b
        # exchange of facing particles with E and S neighbours across unbonded contacts
        for d in range(2):
            if d == 0:
                t = y * L + (x + 1) % L; ks = 1; kt = 3
                if BE[s] > 0:
                    continue
            else:
                t = ((y + 1) % L) * L + x; ks = 2; kt = 0
                if BS[s] > 0:
                    continue
            if G[t] < 0 or np.random.random() >= r_pair:
                continue
            p = face(G[s], ks); q = face(G[t], kt)
            G[s] = set_face(G[s], ks, q)
            G[t] = set_face(G[t], kt, p)
            stats[5] += 1
        if not nb and np.random.random() < p_rot:
            G[s] = rot_cw(G[s]) if np.random.random() < 0.5 else rot_ccw(G[s])
            stats[3] += 1
    # 4. cluster motion
    root = clusters(G, BE, BS, L)
    # gather members per root
    order = np.argsort(root)
    starts = np.full(N, -1, np.int64)
    counts = np.zeros(N, np.int64)
    for idx in range(N):
        s = order[idx]
        r = root[s]
        if r < 0:
            continue
        if starts[r] < 0:
            starts[r] = idx
        counts[r] += 1
    roots = np.where(counts > 0)[0]
    perm = np.random.permutation(len(roots))
    mark = np.full(N, -1, np.int64)
    for pi in range(len(roots)):
        r = roots[perm[pi]]
        n = counts[r]
        if np.random.random() >= 1.0 / n:
            continue
        d = np.random.randint(0, 4)
        dx = DIRS[d, 0]; dy = DIRS[d, 1]
        mem = np.empty(n, np.int64)
        for j in range(n):
            mem[j] = order[starts[r] + j]
        # members may have moved earlier this epoch only if in another cluster (never): fine
        for j in range(n):
            mark[mem[j]] = r
        ok = True
        for j in range(n):
            s = mem[j]
            t = ((s // L + dy) % L) * L + (s % L + dx) % L
            if G[t] >= 0 and mark[t] != r:
                ok = False
                break
        if ok:
            vals = np.empty(n, np.int64); ids = np.empty(n, np.int64)
            be = np.empty(n); bs = np.empty(n)
            for j in range(n):
                s = mem[j]
                vals[j] = G[s]; ids[j] = ID[s]; be[j] = BE[s]; bs[j] = BS[s]
                G[s] = -1; ID[s] = -1; BE[s] = 0.0; BS[s] = 0.0
            for j in range(n):
                s = mem[j]
                t = ((s // L + dy) % L) * L + (s % L + dx) % L
                G[t] = vals[j]; ID[t] = ids[j]; BE[t] = be[j]; BS[t] = bs[j]
            stats[2] += 1
        for j in range(n):
            mark[mem[j]] = -1


# element index: composition (n00, n01, n10, n11) with sum 4 -> 0..34
_ELEM = {}
_k = 0
for a in range(5):
    for b in range(5 - a):
        for c in range(5 - a - b):
            _ELEM[(a, b, c, 4 - a - b - c)] = _k
            _k += 1
ELEMENT_OF_BYTE = np.zeros(256, np.int64)
for _b in range(256):
    _cnt = [0, 0, 0, 0]
    for _kk in range(4):
        _p = (_b >> (6 - 2 * _kk)) & 3
        _cnt[[0, 1, 2, 3][_p]] += 1
    ELEMENT_OF_BYTE[_b] = _ELEM[(_cnt[0], _cnt[1], _cnt[2], _cnt[3])]
ELEMENT_NAMES = {v: k for k, v in _ELEM.items()}


def charge_of_byte(b):
    return 8 - 2 * bin(int(b)).count("1")


class Chem:
    def __init__(self, L=64, density=0.5, T=0.6, Ei=2.0, Ec=1.0, specific=True, p_rot=0.5,
                 r_pair=1e-3, seed=0):
        self.params = dict(L=L, density=density, T=T, Ei=Ei, Ec=Ec, specific=specific,
                           p_rot=p_rot, r_pair=r_pair, seed=seed, physics='chem-C1')
        rng = np.random.default_rng(seed)
        N = L * L
        self.L = L
        self.G = np.full(N, -1, np.int64)
        occ = rng.random(N) < density
        self.G[occ] = rng.integers(0, 256, occ.sum())
        self.ID = np.full(N, -1, np.int64)
        self.ID[occ] = np.arange(occ.sum())
        self.BE = np.zeros(N); self.BS = np.zeros(N)
        # matched null (pre-registered): share of complementary contacts from the initial
        # particle composition, and the specific rule's mean energy over those contacts
        g = self.G[occ]
        fr = np.array([((g[:, None] >> np.array([6, 4, 2, 0])) & 3 == p).mean() for p in range(4)])
        ion = 2 * fr[0] * fr[3]
        cov = 2 * fr[1] * fr[2]
        self.f_null = float(ion + cov)
        self.E_null = float((ion * Ei + cov * Ec) / (ion + cov))
        seed_rng_c(np.int64(seed) + 1)
        self.stats = np.zeros(8, np.int64)

    def step(self):
        p = self.params
        self.stats[:] = 0
        epoch_c(self.G, self.ID, self.BE, self.BS, self.L, float(p['T']), float(p['Ei']),
                float(p['Ec']), p['specific'], self.f_null, self.E_null, float(p['p_rot']),
                float(p['r_pair']), self.stats)
        return self.stats.copy()

    def bonds(self):
        """Set of bonds as frozenset of the two atom IDs, with energy."""
        L = self.L
        out = {}
        for s in np.where(self.BE > 0)[0]:
            x, y = s % L, s // L
            out[frozenset((int(self.ID[s]), int(self.ID[y * L + (x + 1) % L])))] = float(self.BE[s])
        for s in np.where(self.BS > 0)[0]:
            x, y = s % L, s // L
            out[frozenset((int(self.ID[s]), int(self.ID[((y + 1) % L) * L + x])))] = float(self.BS[s])
        return out
