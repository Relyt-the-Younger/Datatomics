"""Census of non-replicating structure ("minerals") in unified-physics soups.

For a saved soup: run it forward under its own rules for T epochs, snapshotting every dt, and in
parallel run the same soup with execution off (thermal noise only, same seed). A tape that
programs never touch changes only by noise, so its survival matches the noise-only copy.
Per cell we record how long it stayed byte-for-byte unchanged. Tapes are classed at the start as
replicator (two-generation assay) or not, and as inert if, paired with random partners, they make
no writes themselves. Also reported: charge, byte energy, instruction share, exact-duplicate
abundance, and how strongly each cell's binding is concentrated on one neighbour.
usage: census.py soup.npz Q0 [T dt]
"""
import sys, json
import numpy as np
from datatomics import unified2 as H
from datatomics.unified import tape_charge, bind_p
from datatomics.instruments import replicator_assay2
from datatomics.physics import TAPE, STRIP, MAX_STEPS
OPS = np.frombuffer(b"<>{}-+.,[]", np.uint8)

path, Q0 = sys.argv[1], float(sys.argv[2])
T = int(sys.argv[3]) if len(sys.argv) > 3 else 200
dt = int(sys.argv[4]) if len(sys.argv) > 4 else 10
d = np.load(path)


def world(execute):
    w = H.HWorld(Q0=Q0, rate=0.05, e_hot=64, cool=0.01, execute=execute, seed=11)
    w.tapes[:] = d["tapes"]; w.pool[:] = d["pool"]; w.hot[:] = d["hot"]; w.store[:] = np.minimum(d["store"], w.cap)
    return w


def survival(w):
    start = w.tapes.copy()
    alive = np.ones(len(start), bool)
    first_change = np.full(len(start), T + dt)
    for e in range(dt, T + dt, dt):
        for _ in range(dt):
            w.step()
        ch = (w.tapes != start).any(1) & alive
        first_change[ch] = e
        alive &= ~ch
    return first_change


t0 = d["tapes"].copy()
rng = np.random.default_rng(0)
N = len(t0)
# per-tape activity: own writes when paired with random partners in a clean test tube
idx = rng.choice(N, 512, replace=False)
rep = replicator_assay2(t0[idx], rng) >= 0.5
own_writes = np.zeros(len(idx))
for n, i in enumerate(idx):
    tot = 0
    for _ in range(4):
        s = np.concatenate([t0[i], rng.integers(0, 256, TAPE, dtype=np.uint8)])
        pool = np.array([10**6, 10**6]); hot = np.zeros(2, np.int64); st = np.array([MAX_STEPS]); wm = np.zeros((2, 2), np.int64)
        H.run_strip_h(s, pool, hot, st, 10**9, wm, 0)
        tot += wm[0].sum()
    own_writes[n] = tot / 4
inert = own_writes == 0

fc_exec = survival(world(True))
fc_null = survival(world(False))
Q = tape_charge(t0)
bits = np.unpackbits(t0, axis=1).reshape(-1, TAPE, 8).sum(2).astype(int)
byteE = np.abs(8 - 2 * bits).mean(1)
ops = np.isin(t0, OPS).mean(1)
u, inv, cnt = np.unique(t0, axis=0, return_inverse=True, return_counts=True)
dup = cnt[inv.ravel()]
# binding concentration: for each cell, the largest share one neighbour gets of its binding weight
W = 128
offs = [(dx, dy) for dy in range(-2, 3) for dx in range(-2, 3) if (dx, dy) != (0, 0)]
conc = np.zeros(N)
for i in range(N):
    x, y = i % W, i // W
    p = np.array([bind_p(Q[i], Q[((y + dy) % W) * W + (x + dx) % W], Q0) for dx, dy in offs])
    conc[i] = p.max() / p.sum() if p.sum() > 0 else 0.0

def frac(a, m=None):
    return round(float(a.mean() if m is None else a[m].mean()), 4) if (m is None or m.any()) else None

out = dict(soup=path, Q0=Q0, T=T,
           survive_T_exec=frac(fc_exec > T), survive_T_null=frac(fc_null > T),
           survive_50_exec=frac(fc_exec > 50), survive_50_null=frac(fc_null > 50),
           median_unchanged_exec=float(np.median(fc_exec)), median_unchanged_null=float(np.median(fc_null)),
           # cells that programs never touched: changed no sooner than under noise alone
           untouched_share=frac(fc_exec >= fc_null),
           sample_rep_share=frac(rep), sample_inert_share=frac(inert), sample_inert_nonrep=frac(inert & ~rep),
           Q_mean=float(Q.mean()), Q_sd=float(Q.std()),
           Q_mean_untouched=float(Q[fc_exec >= fc_null].mean()), Q_mean_touched=float(Q[fc_exec < fc_null].mean()) if (fc_exec < fc_null).any() else None,
           byteE_untouched=float(byteE[fc_exec >= fc_null].mean()), byteE_touched=float(byteE[fc_exec < fc_null].mean()) if (fc_exec < fc_null).any() else None,
           ops_untouched=float(ops[fc_exec >= fc_null].mean()), ops_touched=float(ops[fc_exec < fc_null].mean()) if (fc_exec < fc_null).any() else None,
           dup_share=frac(dup > 1), dup_max=int(cnt.max()),
           pool1_mean=float(d["pool"][:, 1].mean()), pool0_mean=float(d["pool"][:, 0].mean()),
           bind_conc_mean=float(conc.mean()), bind_conc_gt_half=frac(conc > 0.5))
print(json.dumps(out))
