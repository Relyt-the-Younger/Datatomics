"""Unified physics (U1): unseeded soup, charge binding, byte energy. Tracks ignition and,
from a frozen copy every --net epochs, the who-writes-whom network.

usage: python -m datatomics.runU --seed 0 --Q0 32 --out runs/u1 [--null]
"""
import argparse, json, os, time
import numpy as np
from . import unified as U
from . import unified2 as H2
from .instruments import replicator_assay2, high_order_entropy, dominance
from .raf import analyse
from .run import git_rev

OPS = np.frombuffer(b"<>{}-+.,[]", np.uint8)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--Q0", type=float, default=32.0)
    ap.add_argument("--rate", type=float, default=1e-2)
    ap.add_argument("--k", type=int, default=256)
    ap.add_argument("--act", type=int, default=128)
    ap.add_argument("--epochs", type=int, default=30000)
    ap.add_argument("--every", type=int, default=500)
    ap.add_argument("--net", type=int, default=5000)
    ap.add_argument("--sample", type=int, default=256)
    ap.add_argument("--null", action="store_true", help="matched null: tapes meet but never run")
    ap.add_argument("--physics", default="u1", choices=["u1", "u2"])
    ap.add_argument("--e_hot", type=int, default=64)
    ap.add_argument("--cool", type=float, default=0.01)
    ap.add_argument("--out", default="runs/u1")
    a = ap.parse_args(argv)
    if a.physics == "u2":
        w = H2.HWorld(Q0=a.Q0, rate=a.rate, e_hot=a.e_hot, cool=a.cool, act=a.act,
                      execute=not a.null, seed=7000 + a.seed)
        sampler = H2.sample_events_h
    else:
        w = U.UWorld(Q0=a.Q0, rate=a.rate, k=a.k, act=a.act, execute=not a.null, seed=5000 + a.seed)
        sampler = U.sample_events_u
    name = f"{'null' if a.null else 'q' + str(int(a.Q0))}_s{a.seed}"
    os.makedirs(os.path.join(a.out, "snaps"), exist_ok=True)
    json.dump(dict(name=name, epochs=a.epochs, code=git_rev(), params=w.params,
                   started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
              open(os.path.join(a.out, name + ".meta.json"), "w"), indent=1)
    q0, o0 = U.total_charge(w.tapes, w.pool), U.total_ones(w.tapes, w.pool)
    rng = np.random.default_rng(a.seed + 50_000)
    log = open(os.path.join(a.out, name + ".jsonl"), "w")
    t0 = time.time(); acc = np.zeros(8, np.int64)
    for e in range(a.epochs + 1):
        if e % a.every == 0:
            idx = rng.choice(len(w.tapes), a.sample, replace=False)
            rep = float((replicator_assay2(w.tapes[idx], rng) >= 0.5).mean())
            bits = np.unpackbits(w.tapes, axis=1).reshape(-1, 64, 8).sum(2).astype(np.int64)
            dom, nd, _ = dominance(w.tapes)
            m = dict(epoch=e, rep=rep, hoe=high_order_entropy(w.tapes)[0], n_distinct=nd,
                     byteE=float(np.abs(8 - 2 * bits).mean()), store=float(w.store.mean()),
                     ops=float(np.isin(w.tapes, OPS).mean()),
                     pairs=int(acc[0]), steps=int(acc[1]), writes=int(acc[2]), bath=int(acc[7] if a.physics == 'u1' else acc[6]),
                     dom=dom, hot=float(w.hot.sum(1).mean()) if a.physics == 'u2' else None,
                     conserved=(U.total_charge(w.tapes, w.pool) == q0 and U.total_ones(w.tapes, w.pool) == o0),
                     wall=round(time.time() - t0, 1))
            if e % a.net == 0 and e > 0 and not a.null:
                m["net"] = analyse(sampler(w, 10000, seed=a.seed * 100_003 + e), by="cluster", radius=20)
            log.write(json.dumps(m) + "\n"); log.flush(); acc[:] = 0
        if e % 10000 == 0:
            np.savez_compressed(os.path.join(a.out, "snaps", f"{name}_e{e}.npz"),
                                tapes=w.tapes, pool=w.pool, store=w.store, hot=getattr(w, 'hot', np.zeros(1)))
        if e == a.epochs:
            break
        acc += w.step()
    log.close()


if __name__ == "__main__":
    main()
