"""Replicator fraction by x-band (energy-rich at x=0). usage: xprofile.py snap.npz [W]"""
import sys, numpy as np
from datatomics.instruments import replicator_assay2
T = np.load(sys.argv[1])['tapes']; W = int(sys.argv[2]) if len(sys.argv) > 2 else 128
rng = np.random.default_rng(7); xs = np.arange(len(T)) % W; out = []
for b in range(8):
    idx = rng.choice(np.where((xs >= b*W//8) & (xs < (b+1)*W//8))[0], 64, replace=False)
    out.append(round(float((replicator_assay2(T[idx], rng) >= 0.5).mean()), 2))
print(sys.argv[1].split('/')[-1], out)
