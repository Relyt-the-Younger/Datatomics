"""Summarise Milestone 1: one row per run with ignition epoch (first assay with HOE > 2),
final HOE, and the v2 replicator fraction at the final soup. Writes runs/m1/summary.json."""
import glob, json, os, re
import numpy as np
from datatomics.instruments import replicator_assay2

rows = []
for f in sorted(glob.glob("runs/m1/*.jsonl")):
    name = os.path.basename(f)[:-6]
    r = [json.loads(l) for l in open(f)]
    meta = json.load(open(f[:-6] + ".meta.json"))
    ign = next((d["epoch"] for d in r if d["hoe"] > 2), None)
    last = r[-1]
    final = f[:-6] + ".final.npz"
    snaps = sorted(glob.glob(f"runs/m1/snaps/{name}_e*.npz"),
                   key=lambda s: int(re.search(r"_e(\d+)\.npz", s).group(1)))
    src = final if os.path.exists(final) else (snaps[-1] if snaps else None)
    rep2 = None
    if src:
        T = np.load(src)["tapes"]
        rng = np.random.default_rng(12345)
        idx = rng.choice(len(T), 256, replace=False)
        rep2 = float((replicator_assay2(T[idx], rng) >= 0.5).mean())
    rows.append(dict(run=name, cond=meta["cond"], seed=meta["params"]["seed"],
                     J=meta["params"]["J"], width=meta["params"]["width"],
                     complement=meta["params"].get("complement", False),
                     last_epoch=last["epoch"], budget=meta["epochs"], ignition_epoch=ign,
                     final_hoe=round(last["hoe"], 2), final_rep2=rep2,
                     ignited=bool(ign is not None and rep2 is not None and rep2 >= 0.10 and last["hoe"] > 2)))
json.dump(rows, open("runs/m1/summary.json", "w"), indent=1)
for x in rows:
    print(x["run"], x["last_epoch"], x["ignition_epoch"], x["final_hoe"], x["final_rep2"], x["ignited"])
