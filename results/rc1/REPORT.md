# RC1 report: rule creep (cut-down run)

Pre-registration: results/RC1_PREREGISTRATION.md (with the 2026-12-18 budget addendum). Records: RC1.json.
Ledger: results/RULE_LEDGER.md. Condition: density 0.05, start field 0.1, seeds 0-1, 400k ticks.

## Verdict as pre-registered: KNIFE-EDGE by the bar, but a narrow and interpretable one

4 of 6 variants held (bar: 5). The failures are not scattered; they point at exactly two load-bearing rules.

| Variant | Free rings | Sheets | Big four in top 4 | Holds |
| --- | --- | --- | --- | --- |
| satcore as built (T4) | 41% | 18% | 4 | (reference) |
| core weight 1 | 0% | 0% | 0 | no |
| core weight 2 | 25% | 12% | 4 | yes |
| core weight 5 | 33% | 23% | 4 | yes |
| any full core (no neutrality test) | 39% | 20% | 4 | yes |
| no overlap cost | 29% | 31% | 4 | yes |
| no rim switch | 8% | 58% | 3 | no |
| ablation: no core (sat) | 4% | 2% | 3 | no |
| ablation: no saturation (core3) | 10% | 58% | 3 | borderline |
| ablation: nothing added (edge) | 0.2% | 60% | 1 | no |
| **bedrock `pair` (U = sum of abs q), cold** | **6.5%** | **4%** | 3 | no |

## What carries the result

* **Load-bearing:** a core of weight 2 or more (weight 1 breaks hexagons, as in T3c) and the **rim switch**
  (without it rings fuse into sheets).
* **Removable:** the neutrality test in "closed core" and the overlap cost. Dropping either leaves rings at
  29-39% of matter. These two (ledger A4, A6) can be cut.
* **The ring table is robust.** Wherever rings form at all, the same big-four neutral elements make up 70-92%
  of them, in every variant, including the bedrock rule. Ring *abundance* depends on the added rules; *which*
  rings win does not.

## Bedrock replacement (point 4)

The `pair` rule ("each bit pairs with at most one opposite bit at its vertex", so U = sum over vertices of |q|)
uses no added rule at all. It did not reach the 10% bar, but it gives 30x more free rings than edge-only
(6.5% vs 0.2% cold), almost no sheets (4%), and the big four make up 92% of its rings. So bit-level saturation
reproduces the qualitative picture from bedrock alone; what it lacks is a strong enough core to make rings
abundant and heat-proof (survival 0.5-0.6 vs 0.9).

## Recommendation

Cut A4 and A6. Keep the core weight as a labelled designed parameter with a known working range (2-5), not a
tuned value. The rim switch is the one shape-aware rule still doing real work; the open question is whether a
bit-level version of it (as `pair` is for saturation) exists. Caveats: 2 seeds, one condition.

## RC2 (2026-12-18; pre-registration results/RC2_PREREGISTRATION.md, records RC2.json; 3 seeds, one condition)

| Rule | Free rings | Sheets | Big four in top 4 | Big-four share of rings | Ring survival | T |
| --- | --- | --- | --- | --- | --- | --- |
| satcore (T4 reference) | 40% | 18% | 4 | 86% | 0.90 | 0.74 |
| **lean** (dead rules cut) | 32% | 26% | 4 | 84% | 0.88 | 0.75 |
| **paircore w = 3** (bedrock pairing + core only) | 29% | 60% | 4 | 51% | 0.91 | 1.19 |
| paircore w = 6 | 15% | 55% | 3 | 38% | 0.63 | 1.49 |

* **lean holds** (79% of satcore's ring yield; bar 75%). The neutrality test and overlap cost are gone.
* **paircore w = 3 restores ring yield** (71% of satcore's; bar 50%) with the big four on top, using only
  bedrock pairing plus one designed number (the core weight): no edge-only rule, no rim switch, no
  shape-defined saturation. It is not a full replacement: sheets come back (60%), the big four are only half
  of the rings (more ring variety), and the world runs hotter because pairing releases more heat.
  w = 6 fails (too much heat, rings melt).
