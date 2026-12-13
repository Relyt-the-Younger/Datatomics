# T2 pre-registration: triangle world with edge contacts only

Written before any T2 run. Tyler's pick (decision card, 2026-12-12 19:40Z): drop point contacts, so bits
interact only across shared edges, then re-test whether tetrahedron nets win.

## Rule

Same triangle world as T1 (datatomics/triworld.py): square cells split into up and down triangles, a
site is empty or holds one 3-bit digiton, Margolus block moves (column/row swaps, quarter turns, flips
across internal edges) paid from the field lattice gas with symmetric acceptance. Only the force changes
(`TWorld(..., rule='edge')`): for every edge shared by two filled triangles, each of its two vertex
contacts scores +1 if the two corner bits match and -1 if they are opposite. U = sum over contacts,
1 unit of U = 2 field quanta, conserved quantity = quanta + 2U. Bits touching only at a point do not
interact.

## Prediction written before the run (honest)

A tetrahedron net (one triangle plus its three edge neighbours) has 3 shared edges, so its best energy
is -6. But a straight or zigzag strip of 4 triangles also has 3 shared edges and the same best energy.
So the edge rule removes the corner rule's penalty on tet nets but gives them no special advantage.
I expect tet-net share among 4-clusters near the null (about 0.5x to 1.5x), so P3 most likely NO.
Rings of 6 triangles (6 shared edges for 6 triangles) should be the most bound small shape.

## Design

Identical to T1: L = 64, conditions (density, field) = (0.1, 0.05), (0.1, 0.2), (0.05, 0.02), seeds 0-3,
300,000 ticks, cluster census every 25,000, outcomes pooled over the last 4 censuses. Clusters = sets
of digitons joined by shared edges. Arms: edge rule (new runs) vs null and corner rule. The null and
corner arms are taken unchanged from results/t1/T1.json (same code path, same seeds; the null is
unaffected by the rule choice).

## Outcomes

* **Reversibility (gate):** 3 seeds, density 0.1, field 0.2: run 50,000 ticks forward checking energy
  and kinds every 1,000, rewind 50,000; all must return exactly. Failure = KILL.
* **P1 (kill test), binding makes structure:** in every condition and every seed, edge-rule share of
  digitons in clusters of 3+ exceeds its seed-matched null by at least 0.10. Fails -> KILL.
* **P2, recurring molecules:** in at least one condition, mean pairwise Jaccard of top-10 cluster kinds
  (shape + ones per triangle) across seeds >= 0.3 and >= 0.1 above the null.
* **P3, the tetrahedron net is special:** in at least 2 of 3 conditions, tet-net share among 4-clusters
  is >= 1.5x the null's AND above the corner rule's.

Exploratory (not verdicts): end field density, cluster charge distribution, most common shapes,
ring (6 around a vertex) frequency, comparison of share3 with the corner rule.
