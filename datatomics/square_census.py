import itertools, functools
# square digiton = 4 bits (TL,TR,BL,BR); grid cell (x,y), y grows downward
TL, TR, BL, BR = 0, 1, 2, 3
def contacts(cells):
    s = set(cells); out = []
    for (x, y) in cells:
        if (x + 1, y) in s:
            out += [(((x, y), TR), ((x + 1, y), TL)), (((x, y), BR), ((x + 1, y), BL))]
        if (x, y + 1) in s:
            out += [(((x, y), BL), ((x, y + 1), TL)), (((x, y), BR), ((x, y + 1), TR))]
    return out
def bits(cells, vals):
    return {(c, k): (v >> k) & 1 for c, v in zip(cells, vals) for k in range(4)}
def E_edge(cells, vals):
    b = bits(cells, vals)
    return sum(1 if b[a] == b[c] else -1 for a, c in contacts(cells))
def E_pair(cells, vals):
    b = bits(cells, vals)
    ed = [(a, c) for a, c in contacts(cells) if b[a] != b[c]]
    @functools.lru_cache(None)
    def best(i, used):
        if i == len(ed): return 0
        r = best(i + 1, used)
        a, c = ed[i]
        if a not in used and c not in used:
            r = max(r, 1 + best(i + 1, used | frozenset([a, c])))
        return r
    return -best(0, frozenset())
def study(name, A, B, E, cap=None):
    """A, B: cell lists of two parts. Backbone = best E of A alone (and B), pairing = best duplex extra."""
    allA = list(itertools.product(range(16), repeat=len(A)))
    eA = {v: E(A, v) for v in allA}; mA = min(eA.values()); bestA = [v for v in allA if eA[v] == mA]
    shift = (B[0][0] - A[0][0], B[0][1] - A[0][1])
    best = 0
    for va in bestA[:cap]:
        for vb in bestA[:cap]:
            d = E(A + B, list(va) + list(vb)) - 2 * mA
            best = min(best, d)
    return dict(case=name, rule=E.__name__, backbone=mA, pairing=best, n_bound=len(bestA))
if __name__ == "__main__" and False:
    for n in (2, 3):
        A = [(i, 0) for i in range(n)]; B = [(i, 1) for i in range(n)]
        print(study(f'strand{n} + parallel strand', A, B, E))
    A = [(0, 0), (1, 0), (0, 1), (1, 1)]; B = [(2, 0), (3, 0), (2, 1), (3, 1)]
    print(study('2x2 datatom + datatom side by side', A, B, E, cap=200))

def E_pair_fast(cells, vals):
    """Every bit touches at most 2 contacts, so usable (opposite) contacts form paths and cycles:
    max matching = sum ceil(e/2) over paths, floor(e/2) over cycles."""
    b = bits(cells, vals)
    ed = [(a, c) for a, c in contacts(cells) if b[a] != b[c]]
    adj = {}
    for a, c in ed:
        adj.setdefault(a, []).append(c); adj.setdefault(c, []).append(a)
    seen = set(); m = 0
    for s in adj:
        if s in seen: continue
        comp = []; st = [s]; seen.add(s)
        while st:
            u = st.pop(); comp.append(u)
            for v in adj[u]:
                if v not in seen: seen.add(v); st.append(v)
        e = sum(len(adj[u]) for u in comp) // 2
        m += e // 2 if e == len(comp) else (e + 1) // 2
    return -m
E_pair_fast.__name__ = 'E_pair'
if __name__ == '__main__':
    for n in (2, 3, 4):
        A = [(i, 0) for i in range(n)]; B = [(i, 1) for i in range(n)]
        print(study(f'strand{n} + parallel strand', A, B, E_pair_fast, cap=300))
    A = [(0, 0), (1, 0), (0, 1), (1, 1)]; B = [(2, 0), (3, 0), (2, 1), (3, 1)]
    print(study('2x2 datatom + datatom side by side', A, B, E_pair_fast, cap=300))
    print(study('2x2 datatom + datatom side by side', A, B, E_edge, cap=300))
