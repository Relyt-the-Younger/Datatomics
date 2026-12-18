# N2s pre-registration: does unjamming the rewire move let space form?

Status: fixed before the runs. Follows N2 (KILL, results/n2/REPORT.md). Tyler approved "patch the jam
and rerun a small set" on 2026-12-18, before any fallback to triangulation-preserving moves.

## Change

A SLIDE move is added (datatomics/netspace.py, p_slide = 0.5 of rewire steps). Witness v, two of its
neighbours u and w, and a place x linked to exactly one of them: x's link moves to the other. The set of
such places is unchanged by the move, so the step is its own undo. Links keep their number, the graph
cannot split, and v pays the energy change. This lets links that sit on no triangle travel, which was the
jam in N2 (the toggle could only delete links that were already in a triangle). Tests: exact rewind,
energy conservation, single-step involution (tests/test_netspace.py).

## Worlds

Arms C and D as in N2 (k0 = 6, t0 = 2; D adds f = 2 per tetrahedron), plus slides. N = 4,000 (smaller
than N2's main set, to save budget), seeds 1 and 2, same start, sink (10%) and stop rule as N2 after its
amendments. Baseline without slides at the same size: N2 map world k0 = 6, t0 = 2 (arm D).

## Outcome rules

* "Has a dimension": as N2 (both measures have windows of 3+ points and agree within 0.3).
* PASS: for C or D, both seeds' final states have a dimension, within 0.3 of each other, and the last
  three snapshots agree with the final within 0.3. A larger confirmation run would then be needed.
* PARTIAL: any world has a dimension, or the surface-like share beats the baseline's 17% in both seeds
  of an arm.
* KILL: neither.
No pilot was run.
