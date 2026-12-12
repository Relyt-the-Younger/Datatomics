"""Shape measures for a network world. Only the list of links is used: no coordinates exist.

ball_growth   mean number of places within r steps, N(r), averaged over random centres, and the shell
              S(r) = N(r) - N(r-1). Local dimension d(r) = 1 + dlnS/dlnr (shell form; for a d-dimensional
              lattice S ~ r^(d-1)). Dimension = median over the window where N(r) is between 30 places and
              10% of the world (the 'usable window'); None if the window has fewer than 3 radii.
spectral      lazy random walk return probability P(t) from random sources (exact, by repeated
              multiplication); d_s(t) = -2 dlnP/dlnt. Dimension = median over the window where
              P(t) > 20/N (well above the flat value 1/N) and t >= 8.
diameter      largest distance seen from the sampled centres (a lower bound on the true diameter).
"""
import numpy as np
from collections import deque


def adjacency_lists(w):
    return [w.nbr[a, :w.deg[a]].tolist() for a in range(w.N)]


def bfs(adj, s):
    dist = np.full(len(adj), -1, np.int64)
    dist[s] = 0
    dq = deque([s])
    while dq:
        a = dq.popleft()
        for b in adj[a]:
            if dist[b] < 0:
                dist[b] = dist[a] + 1
                dq.append(b)
    return dist


def ball_growth(adj, rng, n_centres=64):
    N = len(adj)
    cs = rng.choice(N, size=min(n_centres, N), replace=False)
    rows = []
    ecc = 0
    for s in cs:
        d = bfs(adj, int(s))
        m = int(d.max()); ecc = max(ecc, m)
        cnt = np.bincount(d, minlength=m + 1)
        rows.append(np.cumsum(cnt))
    R = max(len(x) for x in rows)
    Nr = np.array([np.mean([x[min(r, len(x) - 1)] for x in rows]) for r in range(R)])
    Sr = np.diff(Nr, prepend=0.0)  # mean number of places at exactly distance r
    slope = np.full(R, np.nan)
    for k in range(2, R - 1):
        if Sr[k - 1] > 0 and Sr[k + 1] > 0:
            # shell estimator: S(r) ~ r^(d-1), so d = 1 + dlnS/dlnr (less small-r bias than N(r))
            slope[k] = 1.0 + (np.log(Sr[k + 1]) - np.log(Sr[k - 1])) / (np.log(k + 1) - np.log(k - 1))
    win = [k for k in range(2, R - 1) if Nr[k] >= 30 and Nr[k + 1] <= 0.1 * N]
    dim = float(np.median(slope[win])) if len(win) >= 3 else None
    drift = float(slope[win[-1]] - slope[win[0]]) if len(win) >= 3 else None
    return dict(Nr=Nr.tolist(), slope=[None if np.isnan(x) else float(x) for x in slope],
                window=[win[0], win[-1]] if win else None, n_window=len(win), dim=dim,
                drift=drift, diameter=int(ecc))


def spectral(adj, rng, n_src=16, t_max=4000):
    N = len(adj)
    deg = np.array([len(a) for a in adj], float)
    src = np.repeat(np.arange(N), [len(a) for a in adj])
    dst = np.concatenate([np.array(a, np.int64) for a in adj])
    cs = rng.choice(N, size=min(n_src, N), replace=False)
    P = np.zeros((N, len(cs)))
    P[cs, np.arange(len(cs))] = 1.0
    ret = []
    ts = []
    t = 0
    while t < t_max:
        # lazy walk: stay with prob 1/2, else move to a uniform neighbour
        out = P / deg[:, None]
        mv = np.zeros_like(P)
        np.add.at(mv, dst, out[src])
        P = 0.5 * P + 0.5 * mv
        t += 1
        if t >= 2 and (t & (t - 1) == 0 or t % max(1, t // 8) == 0):
            ts.append(t); ret.append(float(np.mean(P[cs, np.arange(len(cs))])))
            if ret[-1] < 20.0 / N:
                break
    ts = np.array(ts, float); ret = np.array(ret)
    ds = np.full(len(ts), np.nan)
    for k in range(1, len(ts) - 1):
        ds[k] = -2 * (np.log(ret[k + 1]) - np.log(ret[k - 1])) / (np.log(ts[k + 1]) - np.log(ts[k - 1]))
    win = [k for k in range(1, len(ts) - 1) if ts[k] >= 8 and ret[k] > 20.0 / N]
    dim = float(np.median(ds[win])) if len(win) >= 3 else None
    return dict(t=ts.tolist(), P=ret.tolist(), ds=[None if np.isnan(x) else float(x) for x in ds],
                n_window=len(win), dim=dim)


def summary(w, rng, n_centres=64, n_src=16):
    adj = adjacency_lists(w)
    bg = ball_growth(adj, rng, n_centres)
    sp = spectral(adj, rng, n_src)
    deg = w.deg
    t = w.triangles_per_link()
    return dict(links=int(deg.sum() // 2), mean_deg=float(deg.mean()), max_deg=int(deg.max()),
                deg_sd=float(deg.std()), at_cap=int((deg >= w.K).sum()),
                mean_tri=float(t.mean()) if len(t) else 0.0,
                frac_link_no_tri=float((t == 0).mean()) if len(t) else 0.0,
                d_ball=bg['dim'], d_ball_window=bg['n_window'], d_ball_drift=bg['drift'],
                diameter=bg['diameter'], d_spec=sp['dim'], d_spec_window=sp['n_window'],
                Nr=bg['Nr'], ball_slope=bg['slope'], walk_t=sp['t'], walk_P=sp['P'])


def manifold_fraction(w):
    """Share of places whose neighbours form a single closed cycle (each neighbour linked to exactly
    two others among them). That is what every place looks like in a triangulated surface."""
    adj = [set(w.nbr[a, :w.deg[a]].tolist()) for a in range(w.N)]
    ok = 0
    for v in range(w.N):
        nb = adj[v]
        if len(nb) < 3:
            continue
        sub = {x: adj[x] & nb for x in nb}
        if any(len(t) != 2 for t in sub.values()):
            continue
        x = next(iter(nb)); seen = {x}; st = [x]
        while st:
            y = st.pop()
            for z in sub[y]:
                if z not in seen:
                    seen.add(z); st.append(z)
        ok += len(seen) == len(nb)
    return ok / w.N
