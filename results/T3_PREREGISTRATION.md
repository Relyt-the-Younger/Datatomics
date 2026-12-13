# T3 pre-registration: hexagon rings as the triangle world's atoms

Written before any T3 run. Tyler (2026-12-12 19:54Z) accepted the hexagon ring as the triangle world's
atom because the world chose it in T2. No tetrahedron-specific bond and no declared bound state.
Edge contacts are now the default rule (`TWorld(..., rule='edge')`; T1 code pinned to 'corner').

## Definitions

* **Ring**: the six triangles around one lattice vertex, all filled. **Isolated ring**: a ring whose six
  outer edge neighbours are all empty (a 6-digiton cluster). Code: datatomics/rings.py, checked against
  the cluster detector (21 = 21 on 300 random dense worlds).
* **Ring element**: the sorted ones-counts of its six digitons (84 possible). **Isomer**: the cyclic order
  of ones-counts, up to rotation and reflection. **Ring charge**: sum of digiton charges (3 - 2*ones).
* **Expected composition**: multinomial chance of each element if six digitons were drawn at random from
  the world's own digiton kinds.
* **Survival**: share of isolated rings at time t with an isolated ring of the same element within 3 cells
  1,000 ticks later.
* **Structural classes** (digiton mass): small (cluster < 3), isolated ring, open (3+ with no full hexagon:
  chains, branches), sheet (contains a full hexagon but is not an isolated ring). Plus effective number of
  cluster shapes (exp of Shannon entropy, sizes 3-12, translation only).

## Design

L = 64; density {0.05, 0.1, 0.2} x starting field {0.02, 0.1, 0.3} (9 conditions) x seeds 0-3; 400,000
ticks; census every 25,000; outcomes pooled over the last 4 censuses (300k-400k), each preceded by a
1,000-tick survival probe. Temperature from the field at the end: T = 1/ln((1-n)/n).

## Outcomes

* **Gate, reversibility:** 3 seeds at density 0.1, field 0.1: 50,000 ticks forward with energy and kinds
  checked every 1,000, then rewind. All exact or the run is void.
* **R1, rings are the unit:** in the coldest condition (lowest mean end T), with at least 20 six-clusters,
  rings are >= 50% of six-clusters.
* **R2, rings are stable and melt:** ring survival falls with temperature (Spearman across conditions with
  >= 20 probed rings, rho < 0, p < 0.05) and is >= 0.5 in the coldest condition.
* **R3, a ring periodic table:** in at least one condition, some ring element is enriched >= 2x over its
  expected share (>= 3 observed) in at least 3 of 4 seeds. **R3b, valley of stability:** neutral rings are
  more common than expected in >= 75% of worlds.
* **R4, recurring molecules:** in at least one condition, the top-5 ring elements overlap across seeds
  (mean pairwise Jaccard >= 0.3, seeds with >= 10 rings).
* **D, structural diversity (Tyler's standing test for every physics version):** report each condition's
  dominant structural class and effective shape count. WARNING if one class dominates all 9 conditions.

## Predictions written before the run

R1 yes (T2 gave 67% in the coldest world). R2 yes. R3b yes, since T1/T2 clusters sat near neutral.
R3 likely yes for a few neutral elements. R4 uncertain, maybe at low density only. D: I expect open
chains in hot or dilute worlds, sheets at density 0.2, rings in cold dilute worlds, so no warning.
