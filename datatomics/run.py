"""Run one condition/seed and record everything needed to rerun it.

usage: python -m datatomics.run --cond D --seed 0 --epochs 10000 --out runs/m1
"""
import argparse
import json
import os
import subprocess
import time

import numpy as np

from .physics import World, total_ones
from .instruments import replicator_assay, high_order_entropy, dominance, instruction_density

CONDITIONS = {
    #         conserve use_energy width execute
    "A": dict(conserve=False, use_energy=False, width=16, execute=True),   # BFF limit
    "B": dict(conserve=True, use_energy=False, width=16, execute=True),    # + matter
    "C": dict(conserve=True, use_energy=True, width=16, execute=True),     # + energy gradient
    "D": dict(conserve=True, use_energy=True, width=6, execute=True),      # full physics
    "N": dict(conserve=True, use_energy=True, width=6, execute=False),     # matched null
}


def git_rev():
    try:
        here = os.path.dirname(os.path.abspath(__file__))
        return subprocess.check_output(["git", "-C", here, "rev-parse", "--short", "HEAD"],
                                       text=True).strip()
    except Exception:
        return "unknown"


def measure(world, rng, sample):
    N = len(world.tapes)
    idx = rng.choice(N, size=min(sample, N), replace=False)
    scores = replicator_assay(world.tapes[idx], rng)
    rep = scores >= 0.5
    hoe, h0, k = high_order_entropy(world.tapes)
    dom, ndistinct, top = dominance(world.tapes)
    xs = idx % world.W
    return dict(
        epoch=world.epoch_n,
        rep_frac=float(rep.mean()),
        rep_mean_x=float(xs[rep].mean()) if rep.any() else None,
        hoe=hoe, h0=h0, kbits=k,
        dominance=dom, n_distinct=ndistinct, top_tape=top.hex(),
        op_density=instruction_density(world.tapes),
        ones_frac_tapes=float(np.unpackbits(world.tapes).mean()),
        energy_mean=float(world.energy.mean()),
    )


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--cond", required=True, choices=sorted(CONDITIONS))
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epochs", type=int, default=10000)
    ap.add_argument("--W", type=int, default=128)
    ap.add_argument("--H", type=int, default=128)
    ap.add_argument("--J", type=int, default=256)
    ap.add_argument("--width", type=int, default=None, help="override recognition width")
    ap.add_argument("--complement", action="store_true", help="complementary binding")
    ap.add_argument("--assay-every", type=int, default=250)
    ap.add_argument("--sample", type=int, default=256)
    ap.add_argument("--snap-every", type=int, default=1000)
    ap.add_argument("--out", default="runs/m1")
    a = ap.parse_args(argv)

    params = dict(CONDITIONS[a.cond])
    if a.width is not None:
        params["width"] = a.width
    world = World(W=a.W, H=a.H, J=a.J, seed=a.seed, complement=a.complement, **params)
    name = f"{a.cond}_s{a.seed}" + (f"_w{a.width}" if a.width is not None else "") + \
        (f"_J{a.J}" if a.J != 256 else "") + ("_comp" if a.complement else "")
    os.makedirs(os.path.join(a.out, "snaps"), exist_ok=True)
    meta = dict(name=name, cond=a.cond, epochs=a.epochs, assay_every=a.assay_every,
                sample=a.sample, code=git_rev(), params=world.params,
                started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    with open(os.path.join(a.out, name + ".meta.json"), "w") as f:
        json.dump(meta, f, indent=1)
    ones0 = total_ones(world.tapes, world.pool)
    rng = np.random.default_rng(a.seed + 10_000)
    log = open(os.path.join(a.out, name + ".jsonl"), "w")
    t0 = time.time()
    acc = np.zeros(8, np.int64)
    for e in range(a.epochs + 1):
        if e % a.assay_every == 0:
            m = measure(world, rng, a.sample)
            m.update(pairs=int(acc[0]), steps=int(acc[1]), writes_ok=int(acc[2]),
                     writes_failed=int(acc[3]), mut_ok=int(acc[4]), mut_failed=int(acc[5]),
                     wall=round(time.time() - t0, 1))
            if world.params["conserve"]:
                m["ones_conserved"] = total_ones(world.tapes, world.pool) == ones0
            log.write(json.dumps(m) + "\n")
            log.flush()
            acc[:] = 0
        if a.snap_every and e % a.snap_every == 0:
            np.savez_compressed(os.path.join(a.out, "snaps", f"{name}_e{e}.npz"),
                                tapes=world.tapes, pool=world.pool, energy=world.energy)
        if e == a.epochs:
            break
        acc += world.step()
    np.savez_compressed(os.path.join(a.out, name + ".final.npz"), tapes=world.tapes,
                        pool=world.pool, energy=world.energy)
    log.close()


if __name__ == "__main__":
    main()
