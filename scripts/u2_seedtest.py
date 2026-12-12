"""Calibration only: can planted M1 replicators spread under U2 physics? Also unseeded pilot."""
import sys, json, time
import numpy as np
from datatomics import unified2 as H
from datatomics.instruments import replicator_assay2, high_order_entropy
rate, e_hot, cool, Q0, seeded, ep = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5] == '1', int(sys.argv[6])
rng = np.random.default_rng(1)
w = H.HWorld(rate=rate, e_hot=e_hot, cool=cool, Q0=Q0, seed=5)
if seeded:
    src = np.load('/mnt/project-files/datatomics2/soups/B_s3_w6.final.npz')['tapes']
    cand = src[rng.choice(len(src), 400, replace=False)]
    reps = cand[replicator_assay2(cand, rng) >= 0.5]
    for y in range(58, 70):
        for x in range(58, 70):
            w.tapes[y * 128 + x] = reps[rng.integers(len(reps))]
t0 = time.time()
for e in range(ep + 1):
    st = w.step()
    if e % (ep // 6) == 0:
        idx = rng.choice(len(w.tapes), 256, replace=False)
        rep = float((replicator_assay2(w.tapes[idx], rng) >= 0.5).mean())
        print(json.dumps(dict(rate=rate, e_hot=e_hot, cool=cool, Q0=Q0, seeded=seeded, e=e, rep=rep,
              hoe=round(high_order_entropy(w.tapes)[0], 2), hot=round(float(w.hot.sum(1).mean()), 1),
              store=round(float(w.store.mean())), steps=int(st[1]), writes=int(st[2]), bath=int(st[6]),
              wall=round(time.time() - t0))), flush=True)
from datatomics.instruments import dominance
from collections import Counter
d, nd, top = dominance(w.tapes)
np.savez_compressed(f"runs/ucal/u2_r{rate}_e{e_hot}_s{int(seeded)}.npz", tapes=w.tapes, pool=w.pool, hot=w.hot, store=w.store)
print("FINAL dom", d, "distinct", nd)
c = Counter(t.tobytes() for t in w.tapes)
for t, n in c.most_common(3):
    print(n, t)
from datatomics.physics import run_strip
x = np.frombuffer(c.most_common(1)[0][0], np.uint8).copy()
s = np.concatenate([x, rng.integers(0, 256, 64, dtype=np.uint8)]); st, _, _ = run_strip(s, np.zeros(2, np.int64), False, 8192)
print("top tape with random partner: steps", st, "right half == top", (s[64:] == x).mean(), "left unchanged", (s[:64] == x).mean())
