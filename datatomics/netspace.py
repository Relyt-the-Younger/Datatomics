"""Networked space: a reversible world where space is a graph of places joined by links.

Design study: https://claude.ai/artifact/SBVdrDWzQaMkrVujDsi6Hy (stage N1, bare space, no matter yet).

State (all integers; nothing else exists):
  nbr[N, K]  each place's neighbours, sorted ascending, padded with -1 (K = hard cap on links)
  deg[N]     number of links of each place
  q[N]       quanta held in each place's store, 0..QMAX
  seed       fixes the move schedule; the move at step s depends only on (seed, s) and the state

Space energy (whole quanta):
  U = c * links + g * sum_places (k - k0)^2 + h * sum_links (t - t0)^2 + f * tetrahedra
  k = links of a place, t = triangles a link belongs to, tetrahedra = 4-cliques (added after the N2
  pilot showed corner-sharing tetrahedra satisfy k0=6, t0=2 without making a surface).

Moves (every one is an involution: applied twice, it changes nothing):
  REWIRE  place v (the witness), two of its neighbours u, w (by index in v's sorted list): toggle the
          u-w link. v's list never changes, so the same step picks the same u, w again. The witness
          pays dU from its store; refused if the store would go below 0 or above QMAX (symmetric, so
          the undo is always allowed). A link can only be removed if u, w share the witness, so the
          graph can never split.
  SWAP    place v and its i-th neighbour u swap their stores.
  NUDGE   place v and its i-th neighbour u pass one quantum: if q[v] is even it gains one from u,
          if odd it gives one to u (identity if out of range). Pairs (2m, 2m+1) map to each other.

  SLIDE   (optional, share p_slide of rewire steps; added after N2's KILL) witness v, neighbours u, w as
          above, and a place x linked to exactly one of u, w (picked by index in the sorted set of such
          places, which the move leaves unchanged): x's link moves from that one to the other. This lets a
          link that sits on no triangle travel until it can join one (the N2 jam).

Schedule: step s draws r = splitmix64(seed, s). One move per step, sequential. Reversing: apply steps
s-1, s-2, ..., 0 with the same rule. The schedule is counter-based, so it needs no state to invert.
"""
import numpy as np
from numba import njit

QMAX = 1000
K_CAP = 32
MASK64 = (1 << 64) - 1


@njit(cache=True)
def _mix(x):
    x = (x + np.uint64(0x9E3779B97F4A7C15))
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return x ^ (x >> np.uint64(31))


@njit(cache=True)
def _has(nbr, deg, a, b):
    for i in range(deg[a]):
        x = nbr[a, i]
        if x == b:
            return True
        if x > b:
            return False
    return False


@njit(cache=True)
def _common(nbr, deg, a, b, out):
    """Common neighbours of a and b (sorted merge) into out; returns count."""
    i = 0; j = 0; n = 0
    while i < deg[a] and j < deg[b]:
        x = nbr[a, i]; y = nbr[b, j]
        if x == y:
            out[n] = x; n += 1; i += 1; j += 1
        elif x < y:
            i += 1
        else:
            j += 1
    return n


@njit(cache=True)
def _ncommon(nbr, deg, a, b):
    i = 0; j = 0; n = 0
    while i < deg[a] and j < deg[b]:
        x = nbr[a, i]; y = nbr[b, j]
        if x == y:
            n += 1; i += 1; j += 1
        elif x < y:
            i += 1
        else:
            j += 1
    return n


@njit(cache=True)
def _insert(nbr, deg, a, b):
    d = deg[a]
    p = d
    while p > 0 and nbr[a, p - 1] > b:
        nbr[a, p] = nbr[a, p - 1]
        p -= 1
    nbr[a, p] = b
    deg[a] = d + 1


@njit(cache=True)
def _remove(nbr, deg, a, b):
    d = deg[a]
    p = 0
    while nbr[a, p] != b:
        p += 1
    for k in range(p, d - 1):
        nbr[a, k] = nbr[a, k + 1]
    nbr[a, d - 1] = -1
    deg[a] = d - 1


@njit(cache=True)
def _local(nbr, deg, u, w, C, nc, c, g, k0, h, t0, f):
    """Energy of every term that toggling u-w can change: the u-w link itself, links u-x and w-x for
    common neighbours x (their triangle counts), and the valence terms of u and w."""
    e = g * ((deg[u] - k0) ** 2 + (deg[w] - k0) ** 2)
    if _has(nbr, deg, u, w):
        e += c + h * (nc - t0) ** 2
        if f != 0:
            # tetrahedra (4-cliques) containing u-w: linked pairs among the common neighbours
            m = 0
            for a in range(nc):
                for b in range(a + 1, nc):
                    if _has(nbr, deg, C[a], C[b]):
                        m += 1
            e += f * m
    if h != 0:
        for k in range(nc):
            x = C[k]
            tu = _ncommon(nbr, deg, u, x)
            tw = _ncommon(nbr, deg, w, x)
            e += h * ((tu - t0) ** 2 + (tw - t0) ** 2)
    return e


@njit(cache=True)
def _k4(nbr, deg, a, b, C):
    """Tetrahedra containing link a-b (0 if not linked)."""
    if not _has(nbr, deg, a, b):
        return 0
    nc = _common(nbr, deg, a, b, C)
    m = 0
    for x in range(nc):
        for y in range(x + 1, nc):
            if _has(nbr, deg, C[x], C[y]):
                m += 1
    return m


@njit(cache=True)
def _local3(nbr, deg, u, a, b, C, c, g, k0, h, t0, f):
    """Energy of every term a slide of u between a and b can change: valence of a and b, every link with an
    end in {u, a, b} (link cost + triangle term; each triangle that changes has all its links there), and
    the tetrahedra on links u-a and u-b."""
    e = g * ((deg[a] - k0) ** 2 + (deg[b] - k0) ** 2)
    for z in range(3):
        p = u if z == 0 else (a if z == 1 else b)
        for k in range(deg[p]):
            x = nbr[p, k]
            # count a link between two of {u, a, b} once (from its smaller end)
            if (x == u or x == a or x == b) and x < p:
                continue
            t = _ncommon(nbr, deg, p, x)
            e += c + h * (t - t0) ** 2
    if f != 0:
        e += f * (_k4(nbr, deg, u, a, C) + _k4(nbr, deg, u, b, C))
    return e


@njit(cache=True)
def _symdiff(nbr, deg, a, b, out):
    """Sorted places linked to exactly one of a, b (excluding a and b): the slide candidates."""
    i = 0; j = 0; n = 0
    while i < deg[a] or j < deg[b]:
        if j >= deg[b] or (i < deg[a] and nbr[a, i] < nbr[b, j]):
            x = nbr[a, i]; i += 1
        elif i >= deg[a] or nbr[b, j] < nbr[a, i]:
            x = nbr[b, j]; j += 1
        else:
            i += 1; j += 1
            continue
        if x != a and x != b:
            out[n] = x; n += 1
    return n


@njit(cache=True)
def run_steps(nbr, deg, q, seed, s0, s1, p_rewire, c, g, k0, h, t0, f, qmax, stats, p_slide=0.0):
    """Apply steps s0, s0+1, ..., s1-1 (forward) or, if s1 < s0, steps s0-1, ..., s1 (backward).
    stats[0..3] += rewires accepted (add), (remove), refused, swaps+nudges."""
    N = nbr.shape[0]
    K = nbr.shape[1]
    C = np.empty(K, np.int64)
    S = np.empty(2 * K, np.int64)
    thr = np.uint64(int(p_rewire * 1e9))
    sthr = np.uint64(int(p_slide * 1e9))
    if s1 >= s0:
        step = 1; s = s0; end = s1
    else:
        step = -1; s = s0 - 1; end = s1 - 1
    while s != end:
        r = _mix(np.uint64(seed) * np.uint64(0x100000001B3) ^ np.uint64(s))
        v = np.int64(r % np.uint64(N))
        r2 = _mix(r)
        kind = r2 % np.uint64(1000000000)
        d = deg[v]
        if kind < thr:
            if d >= 2:
                r3 = _mix(r2)
                i = np.int64(r3 % np.uint64(d))
                j = np.int64((r3 >> np.uint64(32)) % np.uint64(d - 1))
                if j >= i:
                    j += 1
                u = nbr[v, i]; w = nbr[v, j]
                linked = _has(nbr, deg, u, w)
                if ((r3 >> np.uint64(8)) % np.uint64(1000000000)) < sthr:
                    # SLIDE: a place x linked to exactly one of u, w moves that link to the other.
                    # The candidate set (u's and w's symmetric difference) is unchanged by the move,
                    # so the same step picks the same x again: an involution. Link count is kept and
                    # the graph cannot split (x-u is replaced by the path x-w-v-u).
                    ns = _symdiff(nbr, deg, u, w, S)
                    if ns == 0:
                        stats[2] += 1
                    else:
                        x = S[np.int64(_mix(r3) % np.uint64(ns))]
                        if _has(nbr, deg, x, u):
                            a = u; b = w
                        else:
                            a = w; b = u
                        if deg[b] >= K:
                            stats[2] += 1
                        else:
                            e0 = _local3(nbr, deg, x, a, b, C, c, g, k0, h, t0, f)
                            _remove(nbr, deg, x, a); _remove(nbr, deg, a, x)
                            _insert(nbr, deg, x, b); _insert(nbr, deg, b, x)
                            e1 = _local3(nbr, deg, x, a, b, C, c, g, k0, h, t0, f)
                            nq = q[v] - (e1 - e0)
                            if nq < 0 or nq > qmax:
                                _remove(nbr, deg, x, b); _remove(nbr, deg, b, x)
                                _insert(nbr, deg, x, a); _insert(nbr, deg, a, x)
                                stats[2] += 1
                            else:
                                q[v] = nq
                                stats[0] += 1; stats[1] += 1
                elif (not linked) and (deg[u] >= K or deg[w] >= K):
                    stats[2] += 1
                else:
                    nc = _common(nbr, deg, u, w, C)
                    e0 = _local(nbr, deg, u, w, C, nc, c, g, k0, h, t0, f)
                    if linked:
                        _remove(nbr, deg, u, w); _remove(nbr, deg, w, u)
                    else:
                        _insert(nbr, deg, u, w); _insert(nbr, deg, w, u)
                    e1 = _local(nbr, deg, u, w, C, nc, c, g, k0, h, t0, f)
                    nq = q[v] - (e1 - e0)
                    if nq < 0 or nq > qmax:
                        if linked:
                            _insert(nbr, deg, u, w); _insert(nbr, deg, w, u)
                        else:
                            _remove(nbr, deg, u, w); _remove(nbr, deg, w, u)
                        stats[2] += 1
                    else:
                        q[v] = nq
                        if linked:
                            stats[1] += 1
                        else:
                            stats[0] += 1
        else:
            if d >= 1:
                r3 = _mix(r2)
                i = np.int64(r3 % np.uint64(d))
                u = nbr[v, i]
                if (r3 >> np.uint64(40)) & np.uint64(1):
                    t = q[v]; q[v] = q[u]; q[u] = t
                else:
                    a = q[v]; b = q[u]
                    if a % 2 == 0:
                        if a + 1 <= qmax and b - 1 >= 0:
                            q[v] = a + 1; q[u] = b - 1
                    else:
                        if a - 1 >= 0 and b + 1 <= qmax:
                            q[v] = a - 1; q[u] = b + 1
                stats[3] += 1
        s += step


# ------------------------------------------------------------------ python-side world

class NetWorld:
    def __init__(self, N, edges, quanta, c=1, g=0, k0=6, h=0, t0=2, f=0, p_rewire=0.5, seed=0, p_slide=0.0,
                 K=K_CAP, qmax=QMAX):
        self.N = N; self.K = K
        self.nbr = -np.ones((N, K), np.int64)
        self.deg = np.zeros(N, np.int64)
        adj = [set() for _ in range(N)]
        for a, b in edges:
            if a != b:
                adj[a].add(b); adj[b].add(a)
        for a in range(N):
            nb = sorted(adj[a])
            if len(nb) > K:
                raise ValueError('degree above cap')
            self.nbr[a, :len(nb)] = nb
            self.deg[a] = len(nb)
        self.q = np.asarray(quanta, np.int64).copy()
        self.c, self.g, self.k0, self.h, self.t0 = int(c), int(g), int(k0), int(h), int(t0)
        self.f = int(f)
        self.p_slide = float(p_slide)
        self.p_rewire = float(p_rewire)
        self.seed = int(seed) & ((1 << 63) - 1)
        self.qmax = int(qmax)
        self.s = 0
        self.stats = np.zeros(4, np.int64)

    def run(self, n):
        run_steps(self.nbr, self.deg, self.q, self.seed, self.s, self.s + n, self.p_rewire,
                  self.c, self.g, self.k0, self.h, self.t0, self.f, self.qmax, self.stats,
                  self.p_slide)
        self.s += n

    def rewind(self, n):
        run_steps(self.nbr, self.deg, self.q, self.seed, self.s, self.s - n, self.p_rewire,
                  self.c, self.g, self.k0, self.h, self.t0, self.f, self.qmax, self.stats,
                  self.p_slide)
        self.s -= n

    # ---- observables
    def edges(self):
        out = []
        for a in range(self.N):
            for k in range(self.deg[a]):
                b = self.nbr[a, k]
                if a < b:
                    out.append((a, int(b)))
        return out

    def n_links(self):
        return int(self.deg.sum() // 2)

    def triangles_per_link(self):
        return np.array([_ncommon(self.nbr, self.deg, a, b) for a, b in self.edges()], np.int64)

    def U(self):
        t = self.triangles_per_link()
        return (self.c * len(t) + self.g * int(((self.deg - self.k0) ** 2).sum())
                + self.h * int(((t - self.t0) ** 2).sum()) + (self.f * self.n_tetrahedra() if self.f else 0))

    def n_tetrahedra(self):
        adj = [set(self.nbr[a, :self.deg[a]].tolist()) for a in range(self.N)]
        n = 0
        for a, b in self.edges():
            C = sorted(adj[a] & adj[b])
            n += sum(1 for i in range(len(C)) for j in range(i + 1, len(C)) if C[j] in adj[C[i]])
        return n // 6

    def total_energy(self):
        return int(self.q.sum()) + self.U()

    def state(self):
        return (self.nbr.copy(), self.deg.copy(), self.q.copy(), self.s)

    def same_state(self, st):
        return (np.array_equal(self.nbr, st[0]) and np.array_equal(self.deg, st[1])
                and np.array_equal(self.q, st[2]) and self.s == st[3])

    def connected(self):
        seen = np.zeros(self.N, bool); seen[0] = True; stack = [0]
        while stack:
            a = stack.pop()
            for k in range(self.deg[a]):
                b = self.nbr[a, k]
                if not seen[b]:
                    seen[b] = True; stack.append(b)
        return bool(seen.all())


# ------------------------------------------------------------------ starting graphs (no geometry)

def random_connected(N, mean_deg, rng, K=K_CAP):
    """Random spanning tree (random attachment) plus random extra links up to the mean degree.
    No geometry is put in: the extra links join uniformly random pairs."""
    order = rng.permutation(N)
    edges = set()
    deg = np.zeros(N, np.int64)
    for k in range(1, N):
        a = int(order[k])
        while True:
            b = int(order[rng.integers(0, k)])
            if deg[b] < K - 1:
                break
        edges.add((min(a, b), max(a, b))); deg[a] += 1; deg[b] += 1
    target = int(mean_deg * N / 2)
    while len(edges) < target:
        a, b = (int(x) for x in rng.integers(0, N, 2))
        if a == b or deg[a] >= K or deg[b] >= K:
            continue
        e = (min(a, b), max(a, b))
        if e in edges:
            continue
        edges.add(e); deg[a] += 1; deg[b] += 1
    return sorted(edges)


def store_temperature(q, qmax=QMAX):
    """Temperature from the stores: for a demon, P(q) ~ exp(-q/T). Max-likelihood T for an untruncated
    geometric distribution with mean m is 1/ln(1 + 1/m) (quanta are whole units)."""
    m = float(np.mean(q))
    if m <= 0:
        return 0.0
    return 1.0 / np.log(1.0 + 1.0 / m)
