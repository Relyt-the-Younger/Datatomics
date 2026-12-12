# T3 report: hexagon rings as the triangle world's atoms

Pre-registration: results/T3_PREREGISTRATION.md (c5750bd). Records: T3.json (pre-registered run), T3x.json
(exploratory replay of the same worlds counting ring kinds), T3c.json (strong-core arms, see below).
Code: datatomics/rings.py, run_t3.py, run_t3x.py, run_t3c.py. Rule: edge contacts (now the default).

## Verdicts as pre-registered

* **Reversibility: PASS.** 3 of 3 exact rewinds.
* **R1, rings are the unit: YES.** In the coldest condition (density 0.05, field 0.02, end T about 0.5),
  rings were 79% of all six-digiton clusters (38 clusters). In warmer worlds 0-26%.
* **R2, rings are stable and melt: NO, by the rule.** Only the coldest condition probed 20 or more rings,
  so the temperature trend could not be tested. There, survival over 1,000 ticks was 0.80-1.00. In every
  condition at T 0.85 or above, every probed ring broke up (survival 0).
* **R3, a ring periodic table: NO.** No element was enriched 2x in 3 of 4 seeds; there were too few free
  rings (0-11 per world) for the test to have power.
* **R3b, valley of stability: YES.** Free rings are overwhelmingly neutral. Expected share of neutral
  rings from random digitons is 18-19%; observed was 100% in all four coldest worlds and 33-100% elsewhere,
  above expectation in every world that had rings.
* **R4, recurring molecules: YES, weakly.** In the coldest condition the top-5 ring elements overlapped
  across seeds (Jaccard 0.75), but on only 3-11 rings per seed.
* **D, structural diversity: no warning.** Dominant class by digiton mass: sheets in cold dilute and
  medium worlds (81%, 59%, 64%, 38%), loose small clusters in every hot world, open chains and branches in
  dense worlds (43%, 49%, 38%). Effective number of cluster shapes 15-112 per world.

## The main finding: rings are favoured, but they don't stay separate

Free rings hold at most 3% of the matter. In the cold worlds most digitons end up in **sheets**: patches of
honeycomb-packed triangles where 60-70% of all digitons sit inside at least one full hexagon. So the
hexagon is the favoured local motif, but rings stick to each other as readily as they form. Under the
edge rule this has to happen: a bond inside a ring and a bond between two rings are the same kind of
shared edge with the same energy, so there is **no gap between intra-ring and inter-ring binding**. Rings
cannot outlive ring-to-ring bonds. This is the direct answer to Tyler's gap question for the edge rule.

## How many kinds of ring are there? (exploratory, T3x)

101 free rings were seen in all 36 worlds together (pooled over the last 100k ticks).

| Level | Possible | Seen | Survived a probe at least once | Stable (>= 50% of >= 3 probes) |
| --- | --- | --- | --- | --- |
| Coarse: (core charge, rim charge) | 7 x 13 | 4 | 1 | 0 |
| Element: sorted ones-counts | 84 | 15 | 6 | 2 |
| Fine: raw 18-bit configuration | ~22,000 after symmetry | 77 | 24 | 3 |

Coarse class (core 0, rim 0) was 87 of the 101: neutral core, neutral rim. The two stable elements were
(1,1,1,2,2,2) and (0,0,2,2,2,3). Every level is far below Tyler's limit of about 200, but this is a floor
set by a small sample, not a measured periodic table. The fine level is not reduced by symmetry, so it
overcounts by up to 12x.
