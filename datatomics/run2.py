"""Milestone 2: restart from an ignited soup and track replicators and parasites,
in the normal spatial world or a well-mixed control.

usage: python -m datatomics.run2 --soup path.npz --seed 0 [--mixed] --out runs/m2
"""
import argparse, json, os, time
import numpy as np
from .physics import World, total_ones
from .instruments import classify, high_order_entropy, dominance
from .run import git_rev


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--soup", default=None, help="saved soup to restart from; omit for a fresh random soup")
    ap.add_argument("--tag", required=True, help="short name for the starting soup")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--mixed", action="store_true")
    ap.add_argument("--epochs", type=int, default=8000)
    ap.add_argument("--J", type=int, default=1024)
    ap.add_argument("--no-energy", action="store_true")
    ap.add_argument("--width", type=int, default=6)
    ap.add_argument("--like", action="store_true", help="like-binds-like instead of complementary")
    ap.add_argument("--radius", type=int, default=2)
    ap.add_argument("--mut", type=float, default=1.2e-4,
                    help="thermal noise: conserved bit-flip rate per bit per epoch (temperature)")
    ap.add_argument("--every", type=int, default=500)
    ap.add_argument("--sample", type=int, default=256)
    ap.add_argument("--out", default="runs/m2")
    a = ap.parse_args(argv)
    world = World(W=128, H=128, radius=a.radius, mut_rate=a.mut, conserve=True, use_energy=not a.no_energy, J=a.J,
                  width=a.width, complement=not a.like, mixed=a.mixed,
                  gradient='symmetric', seed=1000 + a.seed)
    if a.soup:
        world.load_soup(a.soup)
    name = f"{a.tag}_{'mixed' if a.mixed else 'space'}_s{a.seed}"
    os.makedirs(os.path.join(a.out, "snaps"), exist_ok=True)
    json.dump(dict(name=name, soup=a.soup, epochs=a.epochs, code=git_rev(), params=world.params,
                   started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
              open(os.path.join(a.out, name + ".meta.json"), "w"), indent=1)
    ones0 = total_ones(world.tapes, world.pool)
    rng = np.random.default_rng(a.seed + 20_000)
    log = open(os.path.join(a.out, name + ".jsonl"), "w")
    t0 = time.time()
    acc = np.zeros(8, np.int64)
    W = world.W
    for e in range(a.epochs + 1):
        if e % a.every == 0:
            idx = rng.choice(len(world.tapes), a.sample, replace=False)
            labels, s, h = classify(world.tapes[idx], rng)
            xs = idx % W
            dom, nd, _ = dominance(world.tapes)
            m = dict(epoch=e, rep=float((labels == 'replicator').mean()),
                     par=float((labels == 'parasite').mean()),
                     self_mean=float(s.mean()),
                     rep_x=float(xs[labels == 'replicator'].mean()) if (labels == 'replicator').any() else None,
                     hoe=high_order_entropy(world.tapes)[0], n_distinct=nd,
                     pairs=int(acc[0]), steps=int(acc[1]), wfail=int(acc[3]),
                     conserved=total_ones(world.tapes, world.pool) == ones0,
                     wall=round(time.time() - t0, 1))
            log.write(json.dumps(m) + "\n"); log.flush(); acc[:] = 0
        if e % 2000 == 0:
            np.savez_compressed(os.path.join(a.out, "snaps", f"{name}_e{e}.npz"),
                                tapes=world.tapes, pool=world.pool, energy=world.energy)
        if e == a.epochs:
            break
        acc += world.step()
    log.close()


if __name__ == "__main__":
    main()
