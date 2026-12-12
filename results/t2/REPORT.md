# T2 report: triangle world, edge contacts only

Pre-registration: results/T2_PREREGISTRATION.md (ae3f29e). Records: T2.json. Code: datatomics/triworld.py
(`rule='edge'`), datatomics/run_t2.py. Null and corner arms are T1's records (results/t1/T1.json).

## Verdicts as pre-registered

* **Reversibility: PASS.** 3 of 3 exact rewinds over 50,000 ticks; energy and kinds never drifted.
* **P1, binding makes structure (kill test): PASS, much stronger than the corner rule.** Share of
  digitons in clusters of 3 or more:

| Condition | Edge rule (4 seeds) | Corner rule (T1) | Null | Field at end (edge) |
| --- | --- | --- | --- | --- |
| density 0.1, field 0.05 | 0.77, 0.76, 0.75, 0.76 | 0.33-0.34 | 0.06-0.09 | 0.21-0.22 |
| density 0.1, field 0.2 | 0.51, 0.49, 0.48, 0.48 | 0.22-0.26 | 0.07-0.09 | 0.29 |
| density 0.05, field 0.02 | 0.91, 0.90, 0.90, 0.87 | 0.45-0.52 | 0.02 | 0.11-0.12 |

* **P2, recurring molecules: NO.** Top-10 kind Jaccard across seeds 0.09, 0.09, 0.02 (bar 0.3).
* **P3, the tetrahedron net is special: NO** (passes in 1 of 3 conditions, 2 needed). Tet-net share of
  4-clusters, edge / null / corner:
  * density 0.1, field 0.05: 15.3% / 16.3% / 3.8% (177 edge 4-clusters)
  * density 0.1, field 0.2: 15.2% / 10.9% / 8.0% (323), 1.4x the null, just short of 1.5x
  * density 0.05, field 0.02: 12.2% / 0% / 0% (41). This "pass" is against a null with only 4 four-clusters
    in total, so it carries almost no weight.

The prediction written before the run held: dropping point contacts removes the corner rule's penalty on
tet nets (they return to roughly their chance share) but gives them no advantage, because a strip of four
triangles has the same three shared edges and the same best energy.

## Exploratory

* **The hexagon ring wins in the cold.** Six triangles around one vertex is the only small shape where
  every triangle shares two edges inside the cluster (6 bonds for 6 digitons). Of all 6-clusters, rings
  were 26 of 39 (67%) in the coldest world, 17 of 62 (27%) and 11 of 95 (12%) in the warmer ones. The ring
  is 1 of 12 hexiamond shapes and random placement almost never makes 6-clusters at these densities.
  This matches the coordinator's pre-run guess that six-digiton rings would compete with 4-digiton atoms,
  especially cold.
* Bound clusters are still near neutral (cluster charges pile up at -1, 0, +1), as in T1.
* Less heat released than the corner rule despite more binding: end field 0.21 / 0.29 / 0.12 against T1's
  0.27-0.29 / 0.37-0.38 / 0.15-0.16. Each edge contact counts one pair, while a crowded vertex under the
  corner rule counts many, so bonds are worth less each. Colder worlds are one reason more matter sticks.
* Same caveat as T1: square block grid on a triangular lattice, so motion is anisotropic.

## Reading

Edge contacts make a much stickier, cleaner chemistry than corner contacts, roughly doubling the bound
fraction. But neither rule singles out the tetrahedron net. If the tet net is meant to be the atom, the
physics needs a reason that rewards a closed triangle of three neighbours around one centre and not a
chain: for example a "strong" bond that only acts between a down triangle and its three up neighbours,
or a declared bound state like B1's flat binding. On the bare edge rule, the natural small unit is the
hexagon ring.
