"""TC1 (results/TC1_PREREGISTRATION.md): template-copying existence test on the lean triangle rule.
One DESIGNED template strip in a soup of loose digitons. python -m datatomics.run_tc1"""
import json
import os
from multiprocessing import Pool

import numpy as np

from datatomics.triworld import TWorld
from datatomics.drive import redraw

OUT = 'results/tc1'
L = 64
Y0 = 32               # template row
X0, N = 24, 16        # template x range
DENS = 0.03
F_COLD, F_HOT = 0.05, 0.3
SEEDS = range(4)


def bit(v, c):
    return ((v - 1) >> c) & 1


def make(v_bits):
    return 1 + v_bits[0] + 2 * v_bits[1] + 4 * v_bits[2]


def place_template(w, rng):
    """Strip up(x,Y0), down(x,Y0) for x in X0..X0+N-1 with every internal contact opposite.
    Bottom vertex chain b[0..N], top bits c2 of each up are random."""
    b = rng.integers(0, 2, N + 1); c2 = rng.integers(0, 2, N)
    tpl = {}
    for i in range(N):
        x = X0 + i
        up = (b[i], b[i + 1], c2[i])                          # c0=(x,y), c1=(x+1,y), c2=(x,y+1)
        nxt_c2 = c2[i + 1] if i + 1 < N else rng.integers(0, 2)
        dn = (1 - nxt_c2, 1 - c2[i], 1 - b[i + 1])            # c0=(x+1,y+1) vs up(x+1).c2, c1 vs up(x).c2, c2 vs up(x).c1
        tpl[(0, x)] = make(up); tpl[(1, x)] = make(dn)
    # clear a 3-row band so the template starts bare, then place it
    for y in range(Y0 - 1, Y0 + 2):
        for x in range(X0 - 1, X0 + N + 1):
            w.UP[y * L + x] = 0; w.DN[y * L + x] = 0
    for (o, x), v in tpl.items():
        (w.UP if o == 0 else w.DN)[Y0 * L + x] = v
    w.O[:] = ((w.UP | w.DN) != 0)
    return tpl


def intact(w, tpl):
    return np.mean([(w.UP if o == 0 else w.DN)[Y0 * L + x] == v for (o, x), v in tpl.items()])


def face_stats(w, tpl):
    """Bottom face: down(x, Y0-1) vs up(x, Y0) bottom edge. Top face: up(x, Y0+1) vs down(x, Y0) top edge.
    For each occupied facing site: aligned full complement (both contacts opposite), and the same test
    against the template's bits shifted by k = 1..N-1 positions (sequence-scrambled reference)."""
    bots = [(bit(tpl[(0, X0 + i)], 0), bit(tpl[(0, X0 + i)], 1)) for i in range(N)]    # (b_x, b_x+1)
    tops = [(bit(tpl[(1, X0 + i)], 1), bit(tpl[(1, X0 + i)], 0)) for i in range(N)]    # (at (x,y+1), at (x+1,y+1))
    al = sh = occ = 0
    for i in range(N):
        x = X0 + i
        d = w.DN[(Y0 - 1) * L + x]
        if d:
            occ += 1
            fb = (bit(d, 1), bit(d, 0))       # down c1 at (x,Y0), c0 at (x+1,Y0)
            al += fb[0] != bots[i][0] and fb[1] != bots[i][1]
            sh += np.mean([fb[0] != bots[(i + k) % N][0] and fb[1] != bots[(i + k) % N][1] for k in range(1, N)])
        u = w.UP[(Y0 + 1) * L + x]
        if u:
            occ += 1
            fu = (bit(u, 0), bit(u, 1))       # up c0 at (x,Y0+1), c1 at (x+1,Y0+1)
            al += fu[0] != tops[i][0] and fu[1] != tops[i][1]
            sh += np.mean([fu[0] != tops[(i + k) % N][0] and fu[1] != tops[(i + k) % N][1] for k in range(1, N)])
    return occ, al, sh


def copy_run(w, tpl):
    """Longest run of consecutive fully complementary facing sites on the bottom face, and how many of those
    have their internal copy bonds (down(x,Y0-1)-up(x+1,Y0-1)-down(x+1,Y0-1)) present = a linked copy."""
    best = cur = 0
    for i in range(N):
        x = X0 + i
        d = w.DN[(Y0 - 1) * L + x]
        b0, b1 = bit(tpl[(0, x)], 0), bit(tpl[(0, x)], 1)
        ok = d and bit(d, 1) != b0 and bit(d, 0) != b1
        cur = cur + 1 if ok else 0
        best = max(best, cur)
    return best


def copy_segment(w, tpl):
    """Down-triangle values of the longest complementary run on the bottom face, if every neighbouring pair
    is linked by a filled up triangle between them (a connected copy strand); else None."""
    best = None; cur = []
    for i in range(N + 1):
        x = X0 + i
        d = w.DN[(Y0 - 1) * L + x] if i < N else 0
        ok = i < N and d and bit(d, 1) != bit(tpl[(0, x)], 0) and bit(d, 0) != bit(tpl[(0, x)], 1)
        linked = ok and (not cur or w.UP[(Y0 - 1) * L + x] != 0)
        if ok and linked:
            cur.append((x, int(d)))
        else:
            if len(cur) >= 3 and (best is None or len(cur) > len(best)):
                best = cur
            cur = [(x, int(d))] if ok else []
    return best


def find_released(w, seg):
    """Is the same linked strand (same down values, linking ups present) somewhere other than its birth place?"""
    vals = [v for _, v in seg]; r = len(vals); x_birth = seg[0][0]
    D = w.DN.reshape(L, L); U = w.UP.reshape(L, L)
    for y in range(L):
        for x0 in range(L):
            if y == Y0 - 1 and x0 == x_birth:
                continue
            if all(D[y, (x0 + j) % L] == vals[j] for j in range(r)) and all(U[y, (x0 + j) % L] for j in range(1, r)):
                return True
    return False


def run(seed):
    rng = np.random.default_rng(seed)
    w = TWorld(L, DENS, F_COLD, seed, rule='lean')
    tpl = place_template(w, rng)
    rows = []
    for k in range(20):                         # cold: 100k ticks
        w.run(5000)
        occ, al, sh = face_stats(w, tpl)
        rows.append(dict(t=w.t, intact=float(intact(w, tpl)), occ=occ, aligned=int(al), shifted=float(sh),
                         run=copy_run(w, tpl)))
    before = rows[-1]
    seg = copy_segment(w, tpl)
    # one hot/cold cycle: field redrawn hot everywhere for 5k ticks, then redrawn cold, 20k ticks
    hrng = np.random.default_rng(100 + seed)
    for x in range(L):
        redraw(w.F, L, x, F_HOT, hrng)
    w.run(5000)
    hot = dict(intact=float(intact(w, tpl)), run=copy_run(w, tpl), occ=face_stats(w, tpl)[0],
               copy_len=len(seg) if seg else 0, released=bool(seg and find_released(w, seg)),
               still_in_place=bool(seg and copy_segment(w, tpl) == seg))
    for x in range(L):
        redraw(w.F, L, x, F_COLD, hrng)
    w.run(20000)
    occ, al, sh = face_stats(w, tpl)
    after = dict(intact=float(intact(w, tpl)), occ=occ, aligned=int(al), shifted=float(sh), run=copy_run(w, tpl))
    return dict(seed=seed, rows=rows, before=before, hot=hot, after=after)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    with Pool(4) as pool:
        res = pool.map(run, SEEDS)
    # pooled over censuses with the template >= 90% intact, second half of the cold phase
    A = S = O = 0
    for r in res:
        for row in r['rows'][10:]:
            if row['intact'] >= 0.9:
                A += row['aligned']; S += row['shifted']; O += row['occ']
    p_al = A / O if O else None; p_sh = S / O if O else None
    T1 = bool(O >= 20 and p_al is not None and p_al - p_sh >= 0.2)
    T2 = bool(any(r['hot']['released'] for r in res))
    out = dict(aligned_rate=p_al, shifted_rate=p_sh, n_occupied=O, T1_templating=T1, T2_released=T2,
               copies_before=[r['hot']['copy_len'] for r in res],
               runs_before=[r['before']['run'] for r in res], runs_hot=[r['hot']['run'] for r in res],
               intact_hot=[r['hot']['intact'] for r in res], runs=res)
    with open(f'{OUT}/TC1.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps({k: v for k, v in out.items() if k != 'runs'}, indent=1, default=str))
