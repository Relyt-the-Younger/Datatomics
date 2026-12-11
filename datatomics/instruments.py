"""Instruments: things we detect rather than build."""
import lzma
from collections import Counter

import numpy as np
from numba import njit

from .physics import TAPE, STRIP, MAX_STEPS, run_strip


@njit(cache=True)
def _assay_one(x, partners, ident):
    """Fraction of runs (k partners x 2 orders) in which x copies itself onto the
    partner while surviving itself. Clean test-tube: no conservation, full budget."""
    k = partners.shape[0]
    strip = np.empty(STRIP, np.uint8)
    pool = np.zeros(2, np.int64)
    hits = 0
    need = int(np.ceil(ident * TAPE))
    for p in range(k):
        for order in range(2):
            if order == 0:
                strip[:TAPE] = x
                strip[TAPE:] = partners[p]
            else:
                strip[:TAPE] = partners[p]
                strip[TAPE:] = x
            run_strip(strip, pool, False, MAX_STEPS)
            a = 0
            b = 0
            for t in range(TAPE):
                if strip[t] == x[t]:
                    a += 1
                if strip[TAPE + t] == x[t]:
                    b += 1
            if a >= need and b >= need:
                hits += 1
    return hits / (2.0 * k)


def replicator_assay(tapes, rng, k=8, ident=0.9):
    """Score each tape; a tape is a replicator if score >= 0.5."""
    scores = np.empty(len(tapes))
    for n, x in enumerate(tapes):
        partners = rng.integers(0, 256, size=(k, TAPE), dtype=np.uint8)
        scores[n] = _assay_one(np.ascontiguousarray(x), partners, ident)
    return scores


def high_order_entropy(tapes):
    """BFF's activity signal: Shannon entropy (bits/byte) minus compressed bits/byte."""
    raw = np.ascontiguousarray(tapes).tobytes()
    counts = np.bincount(np.frombuffer(raw, np.uint8), minlength=256).astype(float)
    p = counts[counts > 0] / counts.sum()
    h0 = float(-(p * np.log2(p)).sum())
    k = 8.0 * len(lzma.compress(raw, preset=6)) / len(raw)
    return h0 - k, h0, k


def dominance(tapes):
    c = Counter(t.tobytes() for t in tapes)
    top, n = c.most_common(1)[0]
    return n / len(tapes), len(c), top


def instruction_density(tapes):
    ops = np.frombuffer(b"<>{}-+.,[]", np.uint8)
    return float(np.isin(tapes, ops).mean())
