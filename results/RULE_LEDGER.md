# Rule ledger: the triangle world (as of 2026-12-13)

Every rule and parameter in the current triangle physics (datatomics/triworld.py, rule `satcore`), sorted into
**bedrock** (Tyler's agreed fundamentals: bits, the opposite-attract rule, a conserved energy field,
reversibility and locality), **engine** (choices any implementation of the bedrock has to make, which could
still bias results), and **added** (rules introduced along the way to get a result). For each: where it came
from, why, and whether it has been tested by removing it.

## Bedrock

| # | Rule | Origin | Notes |
| --- | --- | --- | --- |
| B1 | Matter is bits; a digiton is 3 bits on a triangle (charge = zeros - ones) | Tyler, triangle model (simplex principle), 2026-12-12 | Datatom is not declared; atoms must emerge. |
| B2 | Opposite bits attract, matching bits repel, one unit per contact | Tyler's sketches 16:39Z / 16:46Z | Where contacts happen is rule A1 below. |
| B3 | Energy is conserved and carried by a field of quanta (light/heat) living in the same cells | Energy redesign, approved 2026-12-12 | Binding releases quanta, breaking needs them. |
| B4 | Every update is a local, reversible involution; a move happens only if the block's field can pay | Design study, approved | Exact rewinds checked in every run. |

## Engine (needed to run the bedrock at all)

| # | Choice | Why | Tested? |
| --- | --- | --- | --- |
| E1 | Triangular lattice made by cutting square cells along a diagonal; 2x2 Margolus blocks | Reuses the square block machinery | No. Known bias: moves are easier along the square axes. A hexagonal block rule would remove it. |
| E2 | Field = 4-channel HPP lattice gas; collisions turn alternate ways; in blocks with matter the field quarter-turns (scatter) | HPP is the simplest reversible gas; scatter fixed heat being trapped in matter (R1) | Scatter vs none tested in R1/R3. |
| E3 | Exchange rate 1 unit of energy = 2 quanta; a move can pay at most 12 quanta (6 units) | Payment uses diagonal slot pairs in one block | No. Big energy changes are simply refused, which silently caps how strong any bond can act. |
| E4 | Move set: swap columns, swap rows, turn every digiton one corner, flip a digiton across an edge (mirrored) | A small set of involutions that moves matter in all directions | No. |
| E5 | Gate: one field channel (t mod 4) decides whether a block moves and which move | Reversible way to make motion depend on heat | No. |
| E6 | Initial state: random digitons (all 8 bit patterns equally likely) at a set density, random field | Unbiased start | Densities and fields swept in T3. |

## Added rules (the creep)

| # | Rule | Added when, by whom, why | Removed and tested? |
| --- | --- | --- | --- |
| A1 | **Edge contacts only**: bits interact only across a shared edge, not at a shared point | T2, Tyler's pick on a card, because point contacts (Tyler's original corner rule) made tetrahedron nets unfavourable | Yes: T1 (corner rule) vs T2. Edge binds about 2x more. The `pair` candidate in RC1 goes back to point contacts. |
| A2 | **Strong core**: at a vertex where all six triangles are filled, the 9 corner pairs that don't share an edge also interact | T3c, Tyler's idea that the six-way centre acts as a strong force | Yes (T3c): weight 1 destroys hexagons; weight 3 doubles ring melting temperature. |
| A3 | **Core weight = 3** | T3c, chosen by me as "deliberately strong" | RC1 sweeps 1, 2, 4, 5. |
| A4 | **Closed core = full AND neutral** (three 0s, three 1s at the centre) | T4, my definition to implement saturation | RC1 tests "any full vertex". |
| A5 | **Rim switch**: edges touching a closed core count only if the edge lies inside that ring | T4, Tyler's pick "saturating rims" | RC1 tests switching it off. |
| A6 | **Overlap cost = 1** per extra closed core a triangle belongs to | T4, my addition so overlapping rings (sheets) cost | RC1 tests 0 and 2. |

Five of the six added rules (A2-A6) exist only to make rings behave as atoms. A2-A6 use the notion of a "full
hexagon", which is a shape, not a property of single bits. That is the clearest sign of creep: the physics now
knows what the answer is supposed to look like.

## Can the added rules come from the bedrock? (point 4)

* **Strong core (A2)** is not new physics: it is Tyler's original point-contact rule switched back on, but only
  at full vertices. What is invented is the restriction to full vertices and the weight 3.
* **Saturation (A4-A6)** in real chemistry comes from single particles, not from shapes: a bond uses up a
  particle's capacity (valence, exclusion). The bit-level version is "each bit can pair with at most one
  opposite bit at its vertex". Then the energy at a vertex is minus the number of pairs that can form,
  min(zeros, ones) = (n - |q|) / 2, so the whole rule is **U = sum over vertices of |q|**. It uses only B1-B4,
  needs no notion of ring, core, rim or weight, and replaces A1-A6 at once. It differs from Tyler's corner rule
  (U = sum of q squared) only in how crowded like-bits are punished: linearly, not quadratically. RC1 tests it
  as the `pair` rule. If rings and the big-four elements come out of it, the creep can be removed entirely.
* If `pair` fails, the honest position is that rings-as-atoms need something beyond B1-B4, and the added rules
  should be kept only if RC1 shows a broad plateau, and labelled as designed.

## RC1 outcome (2026-12-18)

Load-bearing: A2/A3 (core, any weight 2-5) and A5 (rim switch). Removable without loss: A4 (neutrality test) and
A6 (overlap cost). The bedrock `pair` rule gives the same ring table (big four = 92% of rings) and no sheets, but
too few rings (6.5%). Details: results/rc1/REPORT.md.

## RC2 outcome (2026-12-18)

`lean` (A4 and A6 removed) keeps 79% of satcore's ring yield and the same table. `paircore` (bedrock pairing
U = sum |q| + core weight 3, no A1, A5 or A4/A6) keeps 71% of the ring yield and the big four on top, but sheets
return. Remaining designed choices in `paircore`: the full-vertex core and its weight.
