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

## Findings note (banked as the networked-space result, Tyler's choice, 2026-12-18)

Networked space is parked here. What it produced is kept as a finding, not as a failure to make space:

1. **Self-assembly of a corner-sharing tetrahedral network.** Starting from a random tangle, with only
   local, exactly reversible, energy-paid rewiring and no geometry put in, cooling assembles a network in
   which every place sits in exactly two tetrahedra (N = 4,000: about 1,990 tetrahedra; 6 links per place,
   2 triangles per link). With the slide move it reaches the exact minimum energy, so it is a ground state,
   not a frozen glass.
2. **Degeneracy with the sheet.** A flat triangulated sheet and the tetrahedral network cost the same
   energy (3.0 quanta per place) under link cost + valence + triangle terms. Which one forms is decided by
   entropy and by how easy each is to reach, and the network wins.
3. **A melting transition.** On reheating (N2, arm C), the temperature stalls at about 0.58-0.60 while the
   energy rises from 4.0 to 6.0 per place as the tetrahedra dissolve: a latent-heat plateau, the signature
   of a first-order melting transition. Above about 0.7, heating and cooling retrace each other exactly.
4. **The pyrochlore and spin-ice link.** "Every vertex shared by two corner-sharing tetrahedra" is the
   connectivity of the pyrochlore lattice, the home of spin ice. Ours is a disordered, small-world version
   (diameter about 10, spectral dimension about 3.4, no ball-growth window), not the crystal. A natural
   benchmark for later: put two-state bits on the places with Tyler's "zero net charge per tetrahedron"
   rule, which is exactly the spin-ice ice rule (two in, two out = two 0s and two 1s), and check whether
   the residual entropy comes out near Pauling's (1/2) ln(3/2) = 0.20 per place. Not computed here.

To resume: the engine (netspace.py, with slides), measures and runners are on this branch, and
results/n2, results/n2s and both pre-registrations record everything run so far.
