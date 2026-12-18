# N2 report: the bare-space kill test

**Verdict: KILL, as pre-registered.** 23 of 25 planned worlds ran. None reached a measurable dimension
at freeze-out or at any snapshot along the way. The two 1%-drain worlds (rate_C_d0.01, rate_D_d0.01) were
stopped unfinished on 2026-12-18 to save usage budget, at Tyler's request to be frugal. The 3% worlds
had already shown that slower cooling does not help (below), so they could not have changed the verdict.

All worlds conserved energy exactly (stores + space energy + drained quanta) and stayed in one piece.

## Final states (store temperature below 0.15)

| Set | Arm / constants | Mean links | Triangles per link | Tetrahedra | Surface-like places | Diameter | Spectral dim | Ball window |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| main x3 | A: link cost only | 29.4 | 0.08 | 0 | 0% | 4 | 9.0 | none |
| main x3 | B: + valence | 11.2 | 0.00 | 0 | 0% | 6 | 7.5 | none |
| main x3 | C: + triangle term | 6.2 | 1.85 | ~4,400 | 0% | 10 | 3.9 | none |
| main x3 | D: + tetrahedron penalty | 6.0 | 1.61 | ~530 | 2-3% | 10 | 3.5 | none |
| rate 3% | C | 6.2 | 1.72 | 3,365 | 0% | 10 | 4.1 | none |
| rate 3% | D | 6.1 | 1.41 | 65 | 1% | 10 | 4.0 | none |
| map (4k) | D, best: k0=8 t0=2 | 8.0 | 1.85 | 23 | 27% | 7 | 4.3 | none |
| map (4k) | D, longest: k0=4 t0=3 | 4.6 | 1.84 | 1,271 | 4% | 21 | 2.1 | none |

Seeds agreed closely (for example, C's diameter was 10 in all three, with spectral 3.84-3.89).

## What happened

* **A** jams into a dense, triangle-poor hairball. Links in no triangle can never be removed by the
  rewire move, so link cost alone cannot thin the world. P3 (control fails) holds.
* **B** jams into a triangle-free tangle with no moves left: a frozen glass.
* **C** does exactly what its energy asks locally (6 links per place, about 2 triangles per link), but it
  builds a foam of corner-sharing tetrahedra, not a surface. It is a small world.
* **D** suppresses most tetrahedra but freezes as a glass (energy 4.3 per place against 3.0 for a perfect
  triangulated sheet). Only 2-3% of places look like a surface.
* **Slower cooling did not help.** The 3% worlds ended higher in energy than the 10% ones (C 4.4 vs 3.85;
  D 5.1 vs 4.3). I have not traced why; one possibility is that the stop rule catches slow worlds while
  they are still mid-transition.
* **Constants map:** no (k0, t0) produced a window. t0 = 1 jams like B. The most surface-like world was
  k0 = 8, t0 = 2 at 27%.

## Exploratory: reheating (C and D, seed 1)

Above T of about 0.7, heating retraces cooling almost exactly (C: U per place 14.03 at T 1.27 both ways),
so the hot side is in true equilibrium. C shows a **melting plateau**: on reheating, T sits at 0.58-0.60
while the energy climbs from 4.0 to 6.0 per place as the tetrahedra dissolve. That looks like a
first-order melting transition with latent heat. Below about 0.6, cooling and heating differ (hysteresis).

## Not done

The ground-state entropy of the tetrahedral foam (suggested as a spin-ice benchmark) was not computed:
the runner saves measurements, not graphs, so it would need a rerun with graph saving.

## Reading

Local rules on links, triangles and tetrahedra make good local order and no global geometry. The rewire
move set also has a built-in jam: links outside triangles can never be deleted. Per the design study, the
pre-registered fallback is dimension-fixed triangulation moves (Pachner moves), or a rethink of the move
set and energy. That choice belongs to Tyler.
