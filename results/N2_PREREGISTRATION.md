# N2 pre-registration: does a hot tangle freeze out into space with a stable dimension?

Status: fixed before the N2 runs. Design study: https://claude.ai/artifact/SBVdrDWzQaMkrVujDsi6Hy
(Tyler approved the two-layer design and the build, 2026-12-12). Code: datatomics/netspace.py (engine),
datatomics/netmeasure.py (measures), datatomics/run_n2.py (runner), tests/test_netspace.py.

## N0 and N1 (done before this file)

* N0, geometry-blind tools: built by the grid thread (datatomics/graphcensus.py, commit b539d03), tested
  against the triangle world. Reused, not rebuilt. The shape measures here also use only the link list.
* N1, engine: tests pass. 300k-step runs of all four arms rewind bit for bit, total energy (stores +
  space energy) is exactly conserved, every single step is its own undo, and the graph stays in one piece.
* Deviation from the design doc: "with no quanta, nothing moves" is false for this move set. Rewires that
  release energy still happen with empty stores (the witness collects). The cold test checks instead
  that space still never tears.

## Calibration of the measures (disclosed)

Ball growth uses the shell form d(r) = 1 + dlnS/dlnr (the plain N(r) slope read 2.68 on a 22^3 cubic
torus). Results on known graphs: triangular torus 100x100 gives ball 2.00, spectral 2.00; cubic torus
30^3 gives 2.98 and 3.04; a dense random graph (mean degree 6, 10k) has no ball window (spectral 5.7);
a random recursive tree gives ball 4.3 against spectral 2.0 (disagreement flags it).

## Pilots (disclosed; N = 2000, one seed each)

* Arms A, B: freeze into triangle-free tangles (A mean degree ~15, B ~10.8 with no triangles at all).
  Links in no triangle can never be removed by the rewire move, so these worlds jam.
* Arm C (k0 = 6, t0 = 2): freezes at mean degree 6.15 with 1.9 triangles per link, as the energy asks,
  but not into a surface. 77% of places have two separate triangles as their neighbourhood: the world is
  corner-sharing TETRAHEDRA (in a tetrahedron every link is in exactly 2 triangles; two tetrahedra
  sharing a corner give 6 links). Diameter 8-9, spectral dimension ~3.4, no ball window: a small world.
* Arm D was added because of that: arm C plus f = 2 quanta per tetrahedron (4-clique). Pilot: freezes
  glassy, U/N 4.45 against 3.0 for a perfect triangulated sheet, 2% of places surface-like, diameter 9.
* So the expected outcome at the design's constants is KILL. The runs below test whether that is a
  cooling-speed artefact (rate series), a constants artefact (map), or a property of the rule.

## Worlds

Start: random connected graph (random tree + random extra links), mean degree 8, no geometry; total
energy 40 quanta per place. Cooling: blocks of 1000 sweeps; after each block every store loses
ceil(drain x q); snapshot every 10 blocks; stop at store temperature < 0.03 or 600 blocks.

| Set | Arms | N | Seeds | Drain per block | Notes |
| --- | --- | --- | --- | --- | --- |
| main | A, B, C, D | 10,000 | 1, 2, 3 | 10% | C and D seed 1 also reheat (tape returned in reverse) |
| rate | C, D | 10,000 | 1 | 3%, 1% | slower cooling (about 3x and 10x) |
| map | D with k0 in {4, 6, 8}, t0 in {1, 2, 3} | 4,000 | 1 | 10% | coarse constants map |

## Outcome rules

A world "has a dimension" at a snapshot if both measures have a window of at least 3 points and agree
within 0.3. Its dimension is their mean.

* P1 (dimension at freeze-out): for an arm, the final state of all 3 main seeds has a dimension, and the
  three dimensions agree within 0.3.
* P2 (stable): the same arm's last three cooling snapshots each have a dimension within 0.3 of the final.
* P3 (control): arm A fails P1.
* PASS: some arm meets P1 and P2, and P3 holds. Then a doubling run (N = 20,000, 2 seeds) is added;
  diameter ratio must be within 15% of 2^(1/d) and the dimension within 0.3, else downgrade to PARTIAL.
* KILL: no arm meets P1 in the main set, no rate-series world has a final dimension, and no map world has
  a final dimension. (A map or rate world with a dimension and no main-set pass = PARTIAL, with the
  constants named.)
* Exploratory, not scored: reheat hysteresis (shape at matching temperatures, cooling vs reheating),
  manifold fraction, tetrahedra count, degree spread, hyperbolicity of any small-world phase.

Outputs: results/n2/*.json, results/n2/REPORT.md.

## Amendment (2026-12-12 22:50Z, before any scored result was read)

The sandbox restarted at ~22:40Z and killed the runs after one world (rate_C_d0.03) had finished. Its
record showed a flaw in the sink: ceil(drain x q) takes at least one quantum from every non-empty store
each block, so once stores hold about one quantum, any drain rate becomes a sudden quench (that world went
from T 0.47 to 0 in 30 blocks). The sink is changed to floor(drain x q + u), u uniform in [0, 1), which
is proportional on average at every temperature, and the cap is raised from 600 to 1500 blocks so the 1%
series can finish. The voided record is kept in results/n2_void/. Nothing else changes; the pilots above
used the old sink, so their freeze-out was also a quench.

## Amendment 2 (2026-12-12 23:40Z)

Three map worlds (k0 = 4 with t0 = 2 or 3; k0 = 6 with t0 = 3) started with more space energy than the
40-per-place budget, so their stores began empty and they never moved (records in results/n2_void/).
Rule now: stores start with 40N minus the starting space energy, but at least 16 quanta each (the value
the main-set arm D starts with). This changes no main-set or rate world, only map worlds whose start
would have had under 16 per store. Those worlds start hotter than 40 per place in total.

## Amendment 3 (2026-12-12 23:58Z)

With a proportional sink the store temperature only reaches 0.03 when nearly every store is exactly
empty, so worlds ran to the block cap (a 4,000-place map world took 17 minutes). The stop rule is now a
snapshot temperature below 0.15 (mean store ~0.001 quanta; a 1-quantum move is then accepted about once
in a thousand tries, so the world is frozen for practical purposes). Map worlds already finished under
the old rule (k0 = 4 and 6 with t0 = 1, 2, 3) ran colder and are kept as they are.
