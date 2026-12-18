# N2s report: unjamming the rewire move

**Verdict: KILL, as pre-registered.** No world reached a measurable dimension, and arm D's surface-like
share (16-17%) did not beat the no-slide baseline (17%, N2 map world k0 = 6, t0 = 2).

| World | U per place | Links | Triangles per link | Tetrahedra | Surface-like | Diameter | Spectral dim |
| --- | --- | --- | --- | --- | --- | --- | --- |
| slide_C_s1 | 3.01 | 6.00 | 2.00 | 1,991 | 0% | 10 | 3.42 |
| slide_C_s2 | 3.01 | 6.00 | 2.00 | 1,993 | 0% | 9 | 3.45 |
| slide_D_s1 | 4.01 | 6.00 | 1.69 | 108 | 17% | 10 | 3.10 |
| slide_D_s2 | 4.02 | 6.00 | 1.69 | 146 | 16% | 11 | 2.99 |
| baseline (no slide, D) | 4.02 | 6.00 | 1.69 | 150 | 17% | 11 | 3.01 |

All four conserved energy exactly and stayed in one piece.

## What it shows

* **The slide fixed the jam for arm C.** C now reaches the exact minimum energy (3.0 per place, link cost
  only): 4,000 places in about 2,000 tetrahedra, every place shared by two tetrahedra. Without slides C
  stopped at 3.8 with leftover defects. So the N2 foam was not a glass. **The perfect tetrahedral network
  is a true ground state**, and it costs exactly the same energy as a flat triangulated sheet. Under these
  rules, energy does not prefer space; entropy then picks the foam.
* **Arm D did not move.** With tetrahedra penalised, slides land in the same glassy state as without them
  (U 4.0 against a floor of 3.0).

## Reading

The jam was real but was not the bottleneck. The energy terms cannot tell a sheet from a tetrahedral
foam, and penalising tetrahedra leaves a glass. Remaining options (Tyler's call): the pre-registered
fallback of triangulation-preserving moves, an energy term that tells the two apart (for example, rewarding
each place's neighbours forming one ring, which is non-local beyond two steps), or treating the
tetrahedral network as the result: a reversible system that self-assembles a pyrochlore-like network of
corner-sharing tetrahedra.
