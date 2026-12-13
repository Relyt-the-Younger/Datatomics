# L1 pre-registration: does a sun-and-sink light gradient give recurring molecules?

Written before any L1 run. Plan approved by Tyler (2026-12-12 21:27Z, "Let's do it", via the coordinator):
after the saturating-rim test, the next grid stage is a light gradient, asking whether energy flow gives
recurring molecules or a periodic table. Measurements use the new geometry-blind census
(datatomics/graphcensus.py), so they can port to a networked-space successor.

## World

Triangle world, rule `satcore` (T4's winner: edge contacts, strong core weight 3, saturating rims).
L = 64, density 0.05. **Driven arm:** sun column x = 0 redrawn every tick at field occupancy 0.3, sink column
x = 32 at 0.02 (datatomics/drive.py), start field 0.1. **Closed control:** no reservoirs, start field set to
the driven worlds' mean occupancy (measured in a pilot, seed 99, 200k driven ticks) so both arms hold about
the same total heat. 6 seeds each, 400,000 ticks, census every 25,000, outcomes pooled over the last 4.

## Census (geometry-blind)

Clusters = components of the contact graph (filled triangles joined by shared edges). **Exact kind** =
Weisfeiler-Lehman hash with digiton bit patterns as labels; **coarse kind** = the same with labels replaced
by ones-counts. Ring elements from datatomics/rings.py. Clusters assigned to 4 bands by mean distance from
the sun (band 0 hottest, band 3 next to the sink).

## Outcomes

* **P1, energy flow gives recurring molecules (primary):** mean pairwise Jaccard of the top-5 exact kinds
  (clusters of 3+) across driven seeds >= 0.3 AND >= the closed control's + 0.1.
* **P1c:** the same with coarse kinds.
* **P2, ring table:** ring-element top-5 recurrence, driven vs closed (reported with the same bars).
* **P3, sorting (exploratory):** top-5 overlap between the sun band and the sink band within a seed, and
  the ring count by band.
* Diversity (effective number of kinds, topo-class shares) for both arms.

## Prediction written before the run

P1 NO and P1c NO. A steady gradient makes each band close to local equilibrium at its own temperature, so I
expect sorting (rings piling up toward the sink, loose matter at the sun) rather than new molecules that the
closed world lacks. Real flow-selected structures probably need something that cycles matter between hot
and cold, which a steady gradient provides only through slow diffusion. P2: rings recur in both arms
(T4 showed this at equilibrium), so no difference beyond 0.1.
