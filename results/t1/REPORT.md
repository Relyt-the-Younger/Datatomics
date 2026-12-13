# T1 report: the triangle world

Pre-registration: results/T1_PREREGISTRATION.md (ce72660). Records: T1.json. Code: datatomics/triworld.py.

## Verdicts as pre-registered

* **Reversibility: PASS.** 6 of 6 exact rewinds over 50,000 ticks (force and null); energy (quanta + 2U),
  bits and digiton kinds never changed.
* **P1, binding makes structure (kill test): PASS.** Share of digitons in clusters of 3 or more:

| Condition | Corner force (4 seeds) | Null | Field density at end (force) |
| --- | --- | --- | --- |
| density 0.1, field 0.05 | 0.33, 0.34, 0.34, 0.34 | 0.06-0.09 | 0.27-0.29 |
| density 0.1, field 0.2 | 0.22, 0.26, 0.25, 0.25 | 0.07-0.09 | 0.37-0.38 |
| density 0.05, field 0.02 | 0.48, 0.52, 0.49, 0.45 | 0.02 | 0.15-0.16 |

  Every seed beat its null by 0.13 to 0.50. One rule, "opposite bits attract, matching bits repel",
  with no declared atom, no strong force and no valence, holds matter together.
* **P2, a periodic table: NO.** Top-10 kind overlap across seeds was 0.10, 0.05 and 0.06 (bar 0.3).
  The same is true of every world so far; worlds at uniform heat favour no particular molecule.
* **P3, the tetrahedron net is special: NO, and the reverse.** Among 4-triangle clusters, tetrahedron
  nets were 3.8%, 8.0% and 0% with the force against 16.3%, 10.9% and 0% in the null. The corner rule
  disfavours them.

## Why the tetrahedron net loses (exploratory)

The corner rule is exactly "every vertex wants zero net charge" (U = sum of q^2). A vertex can only be
neutral if an even number of bits meet there. In a tetrahedron net, each of the three inner vertices
is touched by three corners (two outer triangles and the centre), so it can never be neutral and
always costs at least one unit. Shapes whose shared vertices collect two, four or six bits (strips,
zigzag chains, and hexagons of six triangles around a vertex) can be fully neutral, so the rule
prefers them. If the tetrahedron net is meant to be the atom, the triangle world needs something
more than the corner rule, or a different way to count a vertex. That is a design question for Tyler.

## Other observations

* Bound clusters are close to neutral. With the force, cluster charges pile up between -1 and +1 (for
  example 64, 50 and 57 clusters at -1, 0 and +1 in one world); without it they are spread from -13 to +7.
* Binding releases a lot of heat. The field rose from 0.05 to about 0.27 and from 0.02 to about 0.15,
  so the coldest worlds possible at these densities are around T 0.6 to 1.0.
* Caveat: the lattice is triangular but the block grid is square, so moves are not equally easy in all
  six directions. A hexagonal block rule would remove that bias.
