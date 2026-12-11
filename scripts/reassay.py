"""Re-assay saved soups with the two-generation assay (v2). Prints one JSON line per file."""
import json, re, sys
import numpy as np
from datatomics.instruments import replicator_assay2, high_order_entropy
for f in sys.argv[1:]:
    T = np.load(f)['tapes']
    rng = np.random.default_rng(12345)
    idx = rng.choice(len(T), 256, replace=False)
    sc = replicator_assay2(T[idx], rng)
    rep = sc >= 0.5
    xs = idx % 128
    print(json.dumps(dict(file=f, rep2=float(rep.mean()), mean_score=float(sc.mean()),
                          rep_mean_x=float(xs[rep].mean()) if rep.any() else None,
                          hoe=high_order_entropy(T)[0], ones=float(np.unpackbits(T).mean()))))
