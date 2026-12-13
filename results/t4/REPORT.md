# T4 report: saturating rims

Pre-registration: results/T4_PREREGISTRATION.md (08f9e9d). Records: T4.json. Code: datatomics/triworld.py
(`rule='sat'`, `'satcore'`), datatomics/run_t4.py. Comparison arms: edge (T3), core3 (T3c).

## Verdicts as pre-registered

* **Gate: PASS.** 4 of 4 exact rewinds over 50,000 ticks, energy constant.
* **G1, the gap opens: YES for satcore, NO for sat.** Peak free-ring share of all digiton mass:
  edge 2.7%, core3 7.2%, sat 8.4%, **satcore 39.3%** (density 0.05, field 0.1), 15x the edge rule.
* **G2, rings beat sheets:** sat in 4 conditions, satcore in all 3 dilute conditions.

| Arm (density 0.05 / 0.1, coldest start) | Free rings | Sheets | Open chains | Loose |
| --- | --- | --- | --- | --- |
| edge | 2.7% / 0.5% | 81% / 64% | 7% / 15% | 10% / 20% |
| core3 | 4.7% / 7.2% | 73% / 64% | 3% / 1% | 19% / 27% |
| sat | 8.4% / 3.6% | 2% / 3% | 79% / 77% | 11% / 16% |
| satcore | 19% / 28% | 8% / 42% | 59% / 3% | 14% / 27% |

At density 0.05, field 0.1 (T about 0.75), satcore puts 39% of all matter in free rings, 19% in sheets.

## What each piece does (exploratory reading)

* **Saturation alone (sat)** does exactly what it says: sheets almost vanish (1-3% of mass) because closed
  rings stop binding outward and overlapping rings pay. But without a strong core, the cheapest bound
  structure becomes open chains and branches (67-79%), and rings only reach 8%.
* **Saturation plus the strong core (satcore)** gives both halves of Tyler's idea: the core makes closing a
  ring worth a lot, and saturation stops closed rings fusing. Free rings are then common (88-172 per world
  at density 0.1) and tough: 1,000-tick survival 0.88-1.00 at T 0.5-0.75, 0.6-0.7 at T 1.5, 0.3-0.4 at T 2.
  Edge-only rings were all gone by T 0.85.
* Sheets still hold 42% at density 0.1 in satcore: at higher density, rings touch often enough that some
  compact patches form anyway.

## A small ring periodic table (exploratory; T3's pre-registered R3/R4 definitions applied to T4 data)

The same few ring elements (sorted ones-counts of the six digitons) win everywhere in satcore:

* **Enriched >= 2x over random in 3 of 4 seeds:** in every one of the 6 satcore conditions (1-5 elements each).
  Under T3's edge rule this never happened.
* **Recurring across seeds:** top-5 Jaccard 0.35-0.83 in every satcore condition (bar 0.3); sat 0.35-0.68.
* **The table:** of 1,958 free rings seen in satcore, 36 elements occurred, and four dominate everywhere:
  (0,1,1,2,2,3) 618, (1,1,1,2,2,2) 265, (1,1,1,1,2,3) 198, (0,1,2,2,2,2) 188. All four are neutral.
  Overall 52-94% of satcore rings are neutral (random expectation 19%), less in hot worlds.
* All counts are far below Tyler's ~200 limit: 36 elements seen, a core of 4-6 that recur.

## Diversity check

No warning: dominant classes differ by condition (rings, open chains, sheets and loose matter each dominate
somewhere across the four arms). In satcore, the dilute cold world is ring-dominated, the denser one
sheet-and-ring, the hot ones loose.

## Caveats

* The T4 rule is designed: "closed core" (full and neutral) is a definition I chose to implement Tyler's
  saturation idea, and the strong-core weight 3 was picked in T3c, not derived.
* Saturation makes the rule reach 2 cells past the block, 4-15x slower than the edge rule.
* Same square-block-on-triangle-lattice anisotropy as T1-T3.
