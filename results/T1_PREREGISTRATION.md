# T1 pre-registration: the triangle world (3-bit digitons, one corner force)

Status: fixed before the T1 runs. Go: Tyler 19:22Z ("Let's do it!") on flat binding as the square
world's default and the triangle world next. Design source: the mechanics dossier
(https://claude.ai/artifact/4g1vGTTNo34w1xoXrZvmxo), triangle fork sections. Code: datatomics/triworld.py.

## World

* Triangular lattice built from an L x L torus of square cells, each cut into an up and a down
  triangle (six triangles meet at every vertex). L = 64, so 8,192 triangle sites. This keeps the proven
  square Margolus machinery (field, gates, payment, heat conduction) at the cost of some lattice
  anisotropy: the block grid is square, the lattice triangular. A true hexagonal block rule is a later
  option.
* A site holds nothing or one digiton: 3 bits, one per corner. Digitons are created by nothing and
  destroyed by nothing; their kind (number of 1s) never changes.
* **One force rule (Tyler's corner rule):** at every vertex, each pair of opposite bits attracts and
  each pair of matching bits repels, one unit per pair, including bits that meet only at a point.
  Because the total number of bits is conserved, this equals U = sum over vertices of q^2 (q = zeros
  minus ones at the vertex): every vertex wants to be neutral. One unit of U = 2 field quanta.
* **No Datatom is declared.** There are no cells of four, no strong force and no valence rule. Any
  bound cluster, including the four-triangle tetrahedron net, has to come out of the corner rule.
* Moves: swap the block's two cell columns or rows, turn every digiton one corner (J/K), or flip one
  digiton across a shared edge into the neighbouring opposite-pointing site (mirrored across that
  edge, trading places with what was there). All gated and paid by the field exactly as revworld,
  at most 12 quanta per move.
* Null arm: identical but with the force off (U never paid), so motion is the same and binding is absent.

## Calibration (disclosed)

Seed 99, density 0.1, field 0.1/0.2/0.3, both arms, 200k ticks. Binding drops U from about 2,400 to
about 750 and heats the field (0.1 to 0.30); clusters of 3+ hold roughly a third of digitons with the
force and under a tenth without; exact bit-pattern cluster kinds never recur (top kinds seen twice at
most), so the recurrence test below uses shape plus composition, not exact bits.

## Runs

Conditions: (density 0.1, field 0.05), (density 0.1, field 0.2), (density 0.05, field 0.02). Both
arms, 4 seeds each (24 runs), 300k ticks. Census every 25k ticks; outcomes pool the last four
censuses (225k-300k).

## Outcomes

Cluster = filled triangles connected through shared edges. Kind = shape (relative positions and
orientations) plus composition (number of 1s of the digiton at each position).

* **P1, binding makes structure (the kill test).** Share of digitons in clusters of 3 or more:
  force exceeds null by >= 0.10 in every seed of every condition. KILL if not, or if any rewind fails.
* **P2, a periodic table.** Per seed, the top 10 kinds among clusters of 3+; mean pairwise Jaccard
  across the 4 seeds. PASS if >= 0.3 and at least 0.1 above the null arm in the same condition, in at
  least one condition. (C1 and C2 failed this test in the square world.)
* **P3, is the tetrahedron net special.** Among 4-triangle clusters, the share that are tetrahedron
  nets (one triangle sharing all three edges with the other three). PASS if the force arm's pooled
  share is >= 1.5x the null arm's in at least two conditions.
* **R, reversibility:** L = 64, density 0.1, field 0.2, both arms, 3 seeds, 50k ticks forward and back:
  exact return; energy (quanta + 2U), bits and digiton kinds constant every 1,000 ticks.

Exploratory: net charge of clusters (do bound clusters approach neutrality), up/down balance in
clusters, size distribution, field temperature reached, the most common kinds drawn out.

Outputs results/t1 (JSON + REPORT.md). Runner datatomics/run_t1.py.
