"""Milestone 3 instrument: who-writes-whom networks and their autocatalytic cores.

Everything here is detected, not built. Nothing in it changes the physics.

1. Trace. `run_strip_traced` is `physics.run_strip` plus bookkeeping: every successful
   write is credited to the half of the strip the instruction pointer was in (the
   *writer*) and the half that was written (the *target*). The strip ends exactly as
   `run_strip` leaves it (checked in the tests).

2. Sample. `sample_events` replays interactions from a frozen soup with the soup's own
   pairing rules (neighbour within radius that binds, or anyone for the well-mixed
   control), its own energy budgets and pools, without changing the soup. Each
   interaction yields up to two *events*, one per half whose content changed:
   (reactant = old tape, product = new tape, catalyst = the tape whose instructions made
   most of the writes into that half; itself if it rewrote itself).

3. Species. Tapes are grouped by leader clustering on Hamming distance in bytes
   (a tape joins the first leader within `radius` bytes, else founds a cluster).
   Species ids are per analysis; the leader tape is kept so species can be compared.

4. RAF. A reaction is (reactant species, product species, catalyst species), kept only
   if seen at least `min_count` times. In this physics any tape is raw material, so the
   reactant counts as food (bits are matter; what is scarce is the know-how to arrange
   them). With that choice the Hordijk-Steel RAF conditions reduce to catalytic closure:
   every catalyst of a kept reaction must be the product of some kept reaction. The
   maxRAF is found by the Hordijk-Steel pruning loop.

5. Cores. Inside the maxRAF, the catalyst->product graph is split into strongly
   connected components. A component with a cycle (two or more species, or one species
   that makes itself) is an *autocatalytic core* (Jain-Krishna). Each core's *reach* is
   the core plus everything reachable from it. Overlap between two cores is the Jaccard
   index of their reaches, weighted by event counts of the species.
"""
from collections import Counter, defaultdict

import numpy as np
from numba import njit

from .physics import (TAPE, STRIP, MAX_STEPS, write_byte, binds,
                      OP_H0_DEC, OP_H0_INC, OP_H1_DEC, OP_H1_INC, OP_DEC, OP_INC,
                      OP_COPY01, OP_COPY10, OP_LOOP, OP_END)


@njit(cache=True)
def run_strip_traced(strip, pool, conserve, budget, wmat):
    """As physics.run_strip, and adds successful writes to wmat[writer_half, target_half]."""
    n = strip.shape[0]
    h0 = np.int64(strip[0]) % n
    h1 = np.int64(strip[1]) % n
    ip = 2
    steps = 0
    limit = min(budget, MAX_STEPS)
    while steps < limit:
        if ip < 0 or ip >= n:
            break
        c = strip[ip]
        wh = 0 if ip < TAPE else 1
        if c == OP_H0_DEC:
            h0 = (h0 - 1) % n
        elif c == OP_H0_INC:
            h0 = (h0 + 1) % n
        elif c == OP_H1_DEC:
            h1 = (h1 - 1) % n
        elif c == OP_H1_INC:
            h1 = (h1 + 1) % n
        elif c == OP_DEC:
            if write_byte(strip, h0, (np.int64(strip[h0]) - 1) & 0xFF, pool, conserve):
                wmat[wh, 0 if h0 < TAPE else 1] += 1
        elif c == OP_INC:
            if write_byte(strip, h0, (np.int64(strip[h0]) + 1) & 0xFF, pool, conserve):
                wmat[wh, 0 if h0 < TAPE else 1] += 1
        elif c == OP_COPY01:
            if strip[h1] != strip[h0]:
                if write_byte(strip, h1, strip[h0], pool, conserve):
                    wmat[wh, 0 if h1 < TAPE else 1] += 1
        elif c == OP_COPY10:
            if strip[h0] != strip[h1]:
                if write_byte(strip, h0, strip[h1], pool, conserve):
                    wmat[wh, 0 if h0 < TAPE else 1] += 1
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
        steps += 1
        ip += 1
    return steps


@njit(cache=True)
def _sample(tapes, pool, energy, W, H, radius, conserve, use_energy, width, complement,
            mixed, n_inter, seed, out_old, out_new, out_cat, out_meta):
    """Replay n_inter interactions from a frozen soup. Writes events into the out arrays:
    out_old/out_new (E, TAPE) old and new content of the changed half, out_cat (E, TAPE)
    the catalyst's tape as it was before the interaction, out_meta (E, 3) = (cell of the
    changed half, writes into that half, 1 if the catalyst is the other tape).
    Returns the number of events and the number of interactions that ran."""
    np.random.seed(seed)
    N = W * H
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
    wmat = np.zeros((2, 2), np.int64)
    E = 0
    ran = 0
    cap = out_old.shape[0]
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
            if binds(tapes, i, j, width, complement):
                partner = j
                break
        if partner < 0:
            continue
        j = partner
        budget = energy[i] + energy[j] if use_energy else MAX_STEPS
        if budget <= 0:
            continue
        ran += 1
        strip[:TAPE] = tapes[i]
        strip[TAPE:] = tapes[j]
        p2[0] = pool[i, 0]
        p2[1] = pool[i, 1]
        wmat[:, :] = 0
        run_strip_traced(strip, p2, conserve, budget, wmat)
        for half in range(2):
            cell = i if half == 0 else j
            other = j if half == 0 else i
            changed = False
            for t in range(TAPE):
                if strip[half * TAPE + t] != tapes[cell, t]:
                    changed = True
                    break
            if not changed or E >= cap:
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


def sample_events(soup, params, n_inter=20000, seed=0):
    """soup: dict with tapes, pool, energy. params: World.params-like dict (needs W, H,
    radius, conserve, use_energy, width, complement, mixed) plus 'cap' (energy cap)."""
    tapes = np.ascontiguousarray(soup['tapes'])
    pool = np.ascontiguousarray(soup['pool']).astype(np.int64)
    energy = np.ascontiguousarray(soup['energy']).astype(np.int64)
    if 'cap' in params:
        energy = np.minimum(energy, params['cap'])
    cap = 2 * n_inter
    old = np.empty((cap, TAPE), np.uint8)
    new = np.empty((cap, TAPE), np.uint8)
    cat = np.empty((cap, TAPE), np.uint8)
    meta = np.zeros((cap, 3), np.int64)
    E, ran = _sample(tapes, pool, energy, params['W'], params['H'], params['radius'],
                     params['conserve'], params['use_energy'], params['width'],
                     params['complement'], params['mixed'], n_inter, seed, old, new, cat, meta)
    return dict(old=old[:E], new=new[:E], cat=cat[:E], meta=meta[:E], ran=ran, n_inter=n_inter)


@njit(cache=True)
def _leader_assign(X, leaders, nlead, radius, out):
    """Greedy leader clustering. leaders has room for len(X) rows; returns new nlead."""
    for a in range(X.shape[0]):
        best = -1
        bestd = radius + 1
        for b in range(nlead):
            d = 0
            for t in range(TAPE):
                if X[a, t] != leaders[b, t]:
                    d += 1
                    if d >= bestd:
                        break
            if d < bestd:
                bestd = d
                best = b
                if d == 0:
                    break
        if best < 0:
            leaders[nlead] = X[a]
            best = nlead
            nlead += 1
        out[a] = best
    return nlead


def species_of(arrays, radius=6):
    """Assign species ids jointly to several (n, TAPE) arrays. Leaders are founded in
    order of abundance (most common exact tapes first), so ids are stable and the
    dominant forms become leaders. Returns (list of id arrays, leader tapes)."""
    allx = np.concatenate(arrays)
    uniq, inv, cnt = np.unique(allx, axis=0, return_inverse=True, return_counts=True)
    order = np.argsort(-cnt, kind='stable')
    leaders = np.empty_like(uniq)
    lab_sorted = np.empty(len(uniq), np.int64)
    nlead = _leader_assign(np.ascontiguousarray(uniq[order]), leaders, 0, radius, lab_sorted)
    lab = np.empty(len(uniq), np.int64)
    lab[order] = lab_sorted
    ids = lab[inv.ravel()]
    out, s = [], 0
    for a in arrays:
        out.append(ids[s:s + len(a)])
        s += len(a)
    return out, leaders[:nlead]


def tag_of(x):
    """Species by binding tag: the last two bytes, the part recognition acts on."""
    return x[:, TAPE - 2].astype(np.int64) * 256 + x[:, TAPE - 1]


def reactions(ev, radius=6, min_count=3, by='tag'):
    """Group events into reactions (reactant, product, catalyst) -> count, by species.
    by='tag': species = binding tag. by='cluster': leader clusters of whole tapes."""
    if by == 'tag':
        r, p, c = tag_of(ev['old']), tag_of(ev['new']), tag_of(ev['cat'])
        leaders = np.unique(np.concatenate([r, p, c]))
    else:
        (r, p, c), leaders = species_of([ev['old'], ev['new'], ev['cat']], radius)
    # the reactant is food (see module doc), so a reaction is identified by what is made
    # and who made it; the reactant slot is kept as -1 for the RAF formalism
    # Only conversions count as production: the changed tape must end up a different
    # species from the one it was. An edit that leaves a tape in its own species makes
    # nothing new (and would otherwise look like self-copying whenever partners already
    # share the catalyst's species, as they do at narrow recognition width).
    conv = r != p
    cnt = Counter((-1, pp, cc) for pp, cc in zip(p[conv].tolist(), c[conv].tolist()))
    kept = {k: v for k, v in cnt.items() if v >= min_count}
    return kept, cnt, leaders, (r, p, c)


def max_raf(rxns, food=frozenset()):
    """Hordijk-Steel maxRAF for reactions whose reactants are food (see module doc):
    repeatedly drop reactions whose catalyst is neither food nor produced by a remaining
    reaction. rxns: iterable of (reactant, product, catalyst). Returns the kept set."""
    R = set(rxns)
    while True:
        produced = {p for (_, p, _) in R} | set(food)
        keep = {x for x in R if x[2] in produced}
        if keep == R:
            return R
        R = keep


def _scc(nodes, adj):
    """Tarjan's strongly connected components (iterative)."""
    index, low, on, stack, comps = {}, {}, set(), [], []
    counter = [0]
    for s in nodes:
        if s in index:
            continue
        work = [(s, iter(adj.get(s, ())))]
        index[s] = low[s] = counter[0]; counter[0] += 1
        stack.append(s); on.add(s)
        while work:
            v, it = work[-1]
            nxt = next(it, None)
            if nxt is None:
                work.pop()
                if work:
                    u = work[-1][0]
                    low[u] = min(low[u], low[v])
                if low[v] == index[v]:
                    comp = []
                    while True:
                        w = stack.pop(); on.discard(w); comp.append(w)
                        if w == v:
                            break
                    comps.append(comp)
            elif nxt not in index:
                index[nxt] = low[nxt] = counter[0]; counter[0] += 1
                stack.append(nxt); on.add(nxt)
                work.append((nxt, iter(adj.get(nxt, ()))))
            elif nxt in on:
                low[v] = min(low[v], index[nxt])
    return comps


def cores(raf, weights=None):
    """Autocatalytic cores of a RAF: SCCs of the catalyst->product graph with a cycle.
    Returns list of dicts: species (set), reach (set), weight (events made by the core)."""
    adj = defaultdict(set)
    nodes = set()
    for (_, p, c) in raf:
        adj[c].add(p)
        nodes.update((p, c))
    out = []
    for comp in _scc(sorted(nodes), adj):
        cs = set(comp)
        if len(cs) == 1:
            v = comp[0]
            if v not in adj.get(v, ()):
                continue
        reach, todo = set(cs), list(cs)
        while todo:
            v = todo.pop()
            for w in adj.get(v, ()):
                if w not in reach:
                    reach.add(w); todo.append(w)
        out.append(dict(species=cs, reach=reach))
    if weights is not None:
        for c in out:
            c['weight'] = sum(n for (_, p, k), n in weights.items() if k in c['species'] and (_, p, k) in raf)
    return out


def overlap(a, b, w=None):
    """Weighted Jaccard of two sets (w: species -> weight; default 1)."""
    f = (lambda s: sum(w.get(x, 0) for x in s)) if w else len
    u = f(a | b)
    return f(a & b) / u if u else 0.0


def analyse(ev, radius=20, min_count=3, min_core_share=0.01, by='tag', rare_n=200):
    """Full Milestone 3 measurement on one event sample."""
    kept, cnt, leaders, (r, p, c) = reactions(ev, radius, min_count, by)
    total = sum(cnt.values())
    conv_share = float((r != p).mean()) if len(r) else 0.0
    raf = max_raf(kept.keys())
    in_raf = sum(kept[x] for x in raf)
    cs = cores(raf, kept)
    # species weight = how often it appears as product (its share of what gets made)
    pw = Counter()
    for (_, pp, _), n in kept.items():
        pw[pp] += n
    big = [x for x in cs if x['weight'] >= min_core_share * total]
    big.sort(key=lambda x: -x['weight'])
    ovs = [overlap(big[i]['reach'], big[j]['reach'], pw)
           for i in range(len(big)) for j in range(i + 1, len(big))]
    self_cat = sum(n for (_, pp, kk), n in cnt.items() if pp == kk)
    # rarefied lineage diversity: among conversions where a species makes a copy of itself,
    # draw `rare_n` at random and take the inverse Simpson index of the copying species, so the
    # number is comparable between samples with very different event counts
    sc = np.array([pp for pp, kk, rr in zip(p.tolist(), c.tolist(), r.tolist()) if pp == kk and rr != pp])
    rare = None
    if len(sc) >= rare_n:
        vals = []
        g = np.random.default_rng(12345)
        for _ in range(20):
            sub = g.choice(sc, rare_n, replace=False)
            _, k = np.unique(sub, return_counts=True)
            q = k / k.sum()
            vals.append(1.0 / (q ** 2).sum())
        rare = float(np.mean(vals))
    return dict(events=total, conversion_share=conv_share, interactions=ev['ran'], species=int(len(leaders)),
                reactions_kept=len(kept), raf_reactions=len(raf),
                raf_share=in_raf / total if total else 0.0,
                n_cores=len(cs), n_big_cores=len(big),
                big_core_sizes=[len(x['species']) for x in big],
                big_core_shares=[x['weight'] / total for x in big],
                overlap_mean=float(np.mean(ovs)) if ovs else None,
                overlap_max=float(np.max(ovs)) if ovs else None,
                self_copy_share=self_cat / total if total else 0.0,
                n_self_copies=int(len(sc)), lineage_div_rarefied=rare,
                other_catalysed_share=float(ev['meta'][:, 2].mean()) if len(ev['meta']) else 0.0)
