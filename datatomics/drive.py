"""Sun-and-sink light gradient for the block worlds.

The bulk stays the same reversible, conserving rule. Two columns of the field are reservoirs: after
every tick the field bits in the SUN column are redrawn at occupancy n_sun (hot) and those in the SINK
column at n_sink (cold). On the torus the sun sits at x = 0 and the sink at x = L/2, so heat flows both
ways round and there is no seam cliff (the M1 flaw). The reservoirs make the world open: energy enters
at the sun and leaves at the sink, so rewinds are no longer exact (by design), but everything between the
two columns still follows the reversible rule.
"""
import numpy as np


def redraw(F, L, x, n, rng):
    """Redraw the 4 field channels of column x at occupancy n. Returns net quanta added."""
    s = np.arange(L) * L + x
    before = int(sum(((F[s] >> ch) & 1).sum() for ch in range(4)))
    new = np.zeros(L, np.uint8)
    for ch in range(4):
        new |= ((rng.random(L) < n).astype(np.uint8) << ch)
    F[s] = new
    return int(sum(((new >> ch) & 1).sum() for ch in range(4))) - before


def run_driven(w, n_ticks, n_sun, n_sink, rng, chunk=1):
    """Advance w (any world with .F, .L, .run) n_ticks with reservoirs; returns (quanta in, quanta out)."""
    L = w.L
    q_in = q_out = 0
    for _ in range(n_ticks // chunk):
        w.run(chunk)
        q_in += redraw(w.F, L, 0, n_sun, rng)
        q_out -= redraw(w.F, L, L // 2, n_sink, rng)
    return q_in, q_out


def profile(w, bins=16):
    """Field occupancy and temperature per x band (averaged over y)."""
    L = w.L
    F = w.F.reshape(L, L)
    occ = sum(((F >> ch) & 1) for ch in range(4)).mean(axis=0) / 4
    occ = occ.reshape(bins, -1).mean(axis=1)
    T = [1 / np.log((1 - n) / n) if 0 < n < 0.5 else float('inf') for n in occ]
    return occ, T
