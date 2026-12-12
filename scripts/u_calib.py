import sys, time, json
import numpy as np
from datatomics import unified as U
from datatomics.instruments import replicator_assay2, high_order_entropy
rate, Q0, ep = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
w = U.UWorld(rate=rate, Q0=Q0, act=int(sys.argv[4]), k=int(sys.argv[5]) if len(sys.argv) > 5 else 8, seed=0)
rng = np.random.default_rng(0); t0 = time.time()
for e in range(ep + 1):
    st = w.step()
    if e % (ep // 5) == 0:
        q = 8 - 2 * np.unpackbits(w.tapes, axis=1).reshape(-1, 64, 8).sum(2).astype(int)
        idx = rng.choice(len(w.tapes), 128, replace=False)
        rep = float((replicator_assay2(w.tapes[idx], rng) >= 0.5).mean())
        Q = U.tape_charge(w.tapes)
        print(json.dumps(dict(rate=rate, Q0=Q0, e=e, pairs=int(st[0]), steps=int(st[1]), writes=int(st[2]),
              pol=int(st[3]), polfail=int(st[4]), byteE=round(float(np.abs(q).mean()), 2),
              store=round(float(w.store.mean()), 1), bath=int(st[7]), act=int(sys.argv[4]), Qsd=round(float(Q.std()), 1),
              hoe=round(high_order_entropy(w.tapes)[0], 2), rep=rep, wall=round(time.time() - t0))), flush=True)
