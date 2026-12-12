"""Viability check (calibration only, not a result): can a known BFF replicator spread
under unified physics? Inject copies of replicators from an M1 soup into a random soup."""
import sys, json, time
import numpy as np
from datatomics import unified as U
from datatomics.instruments import replicator_assay2
rate, act, Q0, K = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
src = np.load('/mnt/project-files/datatomics2/soups/B_s3_w6.final.npz')['tapes']
rng = np.random.default_rng(1)
cand = src[rng.choice(len(src), 400, replace=False)]
reps = cand[replicator_assay2(cand, rng) >= 0.5]
w = U.UWorld(rate=rate, act=act, Q0=Q0, k=K, seed=5)
# a 12x12 patch of replicators in the middle (rich) column band
for y in range(58, 70):
    for x in range(58, 70):
        w.tapes[y * 128 + x] = reps[rng.integers(len(reps))]
t0 = time.time()
for e in range(3001):
    st = w.step()
    if e % 500 == 0:
        idx = rng.choice(len(w.tapes), 256, replace=False)
        rep = float((replicator_assay2(w.tapes[idx], rng) >= 0.5).mean())
        print(json.dumps(dict(rate=rate, act=act, Q0=Q0, k=K, e=e, rep=rep, steps=int(st[1]), writes=int(st[2]),
                              store=round(float(w.store.mean()), 1), store_max=int(w.store.max()),
                              bath=int(st[7]), wall=round(time.time() - t0))), flush=True)
from datatomics.instruments import high_order_entropy, dominance
d, nd, top = dominance(w.tapes)
np.savez_compressed(f"runs/ucal/seed_r{rate}_k{K}_q{Q0}.npz", tapes=w.tapes, pool=w.pool, store=w.store)
print("FINAL", rate, K, Q0, "hoe", round(high_order_entropy(w.tapes)[0], 2), "dom", d, "distinct", nd, "top", bytes(top)[:64])
q = 8 - 2*np.unpackbits(w.tapes, axis=1).reshape(-1, 64, 8).sum(2).astype(int)
print("FINAL byteE", np.abs(q).mean(), "share bytes that are ops", np.isin(w.tapes, np.frombuffer(b"<>{}-+.,[]", np.uint8)).mean())
