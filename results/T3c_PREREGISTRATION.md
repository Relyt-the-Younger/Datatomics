# T3c pre-registration (exploratory arm): a strong core for hexagon rings

Written before any T3c run. Idea from Tyler (2026-12-12 20:24Z, via the coordinator): the ring's six-way
centre point could act as the "strong force", since contacts concentrate there (six corners) and saturate
at six, while the rim only has two- and three-way contact. Question: does that open a gap between binding
inside a ring and binding between rings, so that rings survive temperatures that melt ring-to-ring bonds?

## Rule

Edge contacts as in T2/T3, plus a core term: at any vertex where all six triangles are filled, the nine
corner pairs that do not already share an edge (six at distance 2, three straight across) also interact,
+1 matching, -1 opposite, times a weight w. Arms: `rule='core1'` (w = 1, a plain point contact) and
`rule='core3'` (w = 3, a deliberately strong core). Edge-only arm = T3's records. Same conditions, seeds,
length and census as T3 (datatomics/run_t3.py run(), with the rule as a fourth argument).

## Measures

Per condition: isolated-ring count, ring share of six-clusters, ring survival over 1,000 ticks, and the
mass shares of the four structural classes (small, ring, open, sheet), end temperature.

**Gap opens (pre-registered criterion):** in some arm, isolated rings hold >= 10% of all digiton mass in
at least one condition AND that peak is >= 2x the edge arm's best condition (edge peak = 3%), with rewinds
exact. Otherwise: no gap.

## Prediction written before the run (honest)

Probably NO. The core term rewards every full vertex, and every interior vertex of a sheet is full too.
A digiton inside a sheet touches up to three full vertices, a ring member touches one. So the core term
should strengthen sheets more than isolated rings, making rings condense into sheets more readily, not
less. A real gap probably needs binding that saturates once a ring is closed (so a closed ring has nothing
left to offer its neighbours), which this rule does not provide. The arms are still worth running to
check this argument.
