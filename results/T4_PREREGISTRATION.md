# T4 pre-registration: saturating rims

Written before any T4 run. Tyler chose this on a decision card (2026-12-12 21:22Z) after T3c showed that a
strong core makes rings tougher but they still fuse into honeycomb sheets.

## Rule (`TWorld(..., rule='sat')`, and `'satcore'` = the same plus T3c's core term at weight 3)

A vertex is a **closed core** when all six triangles around it are filled and its six centre bits are
neutral (three 0s, three 1s). An edge contact counts only if (a) neither triangle touches a closed core, or
(b) one of the edge's two endpoints is a closed core, so the edge lies inside that ring. A closed ring's
rim therefore stops binding outward. A triangle that belongs to more than one closed core pays 1 unit per
extra core (a bit can serve only one core), which makes overlapping rings, i.e. compact sheets, costly.
Still local (every term a move can change lies in a 6x6-cell window), reversible and exactly conserving:
tests check energy, rewinds and the rim switch-off. To keep rewinds exact with this longer reach, blocks of
one colour are now visited in reverse order when rewinding; this changes nothing for earlier rules.

## Design

Rings live in dilute worlds and this rule is 4-15x slower, so: density {0.05, 0.1} x field {0.02, 0.1, 0.3}
x seeds 0-3, 400,000 ticks, same census and pooling as T3 (datatomics/run_t3.py run()). Arms: sat and
satcore (new), edge (T3 records) and core3 (T3c records) as comparisons. Rewinds: 2 seeds per arm at
density 0.1, field 0.1, 50,000 ticks.

## Outcomes

* **Gate:** rewinds exact, energy constant.
* **G1, the gap opens (primary):** in some arm, free rings hold >= 10% of all digiton mass in at least one
  condition AND >= 2x the edge rule's peak (2.7%).
* **G2, rings beat sheets:** in some arm and condition, free-ring mass exceeds sheet mass.
* Also reported: ring survival vs temperature, free ring counts, neutral share, and the structural classes
  for the diversity check.

## Prediction written before the run

G1 yes for satcore, probably yes for sat (overlap cost plus rim switch-off removes both routes to sheets).
G2 uncertain. Risk: rings may pack as a separate-ring "foam" (rings touching through switched-off rims,
counted as one big cluster), which the cluster-based census would label as sheet or open, under-reading
G1. If so, I'll report the share of digitons in closed cores as an exploratory check.
