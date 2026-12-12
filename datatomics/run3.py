"""Milestone 3: restart an ignited soup at a given recognition width and record the
who-writes-whom network and its autocatalytic cores as the soup adapts.

usage: python -m datatomics.run3 --soup path.npz --tag A_s0 --width 4 --seed 0 --out runs/m3
"""
import argparse, json, os, time
import numpy as np
from .physics import World, total_ones
from .instruments import classify, high_order_entropy
from .raf import sample_events, analyse
from .run import git_rev


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--soup", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--width", type=int, required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epochs", type=int, default=6000)
    ap.add_argument("--J", type=int, default=1024)
    ap.add_argument("--no-energy", action="store_true", help="condition B physics: conservation, no energy limit")
    ap.add_argument("--every", type=int, default=1000)
    ap.add_argument("--inter", type=int, default=10000, help="interactions sampled per network measurement")
    ap.add_argument("--sample", type=int, default=256)
    ap.add_argument("--out", default="runs/m3")
    a = ap.parse_args(argv)
    world = World(W=128, H=128, radius=2, conserve=True, use_energy=not a.no_energy, J=a.J, width=a.width,
                  complement=False, mixed=False, gradient='symmetric', seed=3000 + a.seed)
    world.load_soup(a.soup)
    name = f"{a.tag}_w{a.width}_s{a.seed}"
    os.makedirs(os.path.join(a.out, "snaps"), exist_ok=True)
    json.dump(dict(name=name, soup=a.soup, epochs=a.epochs, code=git_rev(), params=world.params,
                   inter=a.inter, started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
              open(os.path.join(a.out, name + ".meta.json"), "w"), indent=1)
    p = dict(world.params, cap=world.cap)
    ones0 = total_ones(world.tapes, world.pool)
    rng = np.random.default_rng(a.seed + 30_000)
    log = open(os.path.join(a.out, name + ".jsonl"), "w")
    t0 = time.time()
    for e in range(a.epochs + 1):
        if e % a.every == 0:
            soup = dict(tapes=world.tapes, pool=world.pool, energy=world.energy)
            ev = sample_events(soup, p, n_inter=a.inter, seed=a.seed * 100_003 + e)
            m = dict(epoch=e)
            m["tag"] = analyse(ev, by="tag")
            m["cluster"] = analyse(ev, by="cluster", radius=20)
            idx = rng.choice(len(world.tapes), a.sample, replace=False)
            labels, s, h = classify(world.tapes[idx], rng)
            m.update(rep=float((labels == 'replicator').mean()), par=float((labels == 'parasite').mean()),
                     hoe=high_order_entropy(world.tapes)[0],
                     conserved=total_ones(world.tapes, world.pool) == ones0,
                     wall=round(time.time() - t0, 1))
            log.write(json.dumps(m) + "\n"); log.flush()
        if e == a.epochs:
            np.savez_compressed(os.path.join(a.out, "snaps", f"{name}_e{e}.npz"),
                                tapes=world.tapes, pool=world.pool, energy=world.energy)
            break
        world.step()
    log.close()


if __name__ == "__main__":
    main()
