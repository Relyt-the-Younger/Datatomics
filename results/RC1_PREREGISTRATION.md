# RC1 pre-registration: rule creep, robustness sweep and ablations

Written before any RC1 run. Tyler (2026-12-13 01:07Z): "the most critical thing to tackle is the rule creep".
The rule ledger (results/RULE_LEDGER.md) lists every rule and marks it bedrock or added. This run asks whether
T4's headline (free hexagon rings, and the same four neutral ring elements winning) sits on a broad plateau of
the added choices or on a knife-edge at the values I picked.

## Arms (triangle world, density 0.05, start field 0.1 = T4's peak condition, seeds 0-3, 400,000 ticks,
census as T3/T4, pooled over the last 4 censuses)

Tunable rule `gen`, prm = (core weight, overlap cost, closed core must be neutral, rim switch on). T4's satcore
is (3, 1, yes, yes); tests confirm `gen` reproduces sat and satcore exactly.

* Core-weight sweep: w = 1, 2, 4, 5 (w = 0 and 3 are T4's sat and satcore).
* Saturation-definition variants at w = 3: any full vertex counts as a closed core (no neutrality test);
  no overlap cost; overlap cost 2; no rim switch (overlap cost only).
* Ablations from earlier records at the same condition: no core (T4 sat), no saturation (T3c core3), nothing
  added (T3 edge).
* **Bedrock candidate `pair`:** no core, no saturation, no edge-only choice. At every vertex each bit pairs with
  at most one opposite bit, so the energy is U = sum over vertices of |q| (q = zeros - ones). This is
  saturation as a property of single bits, not of rings. Run at start field 0.02, 0.1 and 0.3.

## Measures

Free-ring share of all digiton mass; ring survival over 1,000 ticks; the four most common ring elements and
how many of T4's "big four" are among them (big four = (0,1,1,2,2,3), (1,1,1,2,2,2), (1,1,1,1,2,3),
(0,1,2,2,2,2)); share of rings that are big-four; neutral share; end temperature.

## Outcomes

* **An arm holds** if free rings are >= 10% of mass AND >= 3 of its top-4 elements are big-four.
* **PLATEAU** if >= 6 of the 8 new `gen` arms hold. Otherwise **KNIFE-EDGE**, and T4's result is treated as
  a product of the chosen parameters.
* **Bedrock replacement viable** if `pair` holds in at least one of its three conditions.

## Predictions written before the run

w = 2, 4, 5 hold; w = 1 probably fails (in T3c a weight-1 core broke hexagons). No-overlap-cost probably holds
(the rim switch does most of the work); no-rim-switch probably fails (rings fuse). Any-full-core: rings hold,
but fewer are neutral. So I expect 5-6 of 8 to hold, near the plateau bar. `pair`: I expect it NOT to hold,
because a vertex with an odd number of corners still can't be neutral, but it is the cleanest candidate and
worth the run. The big four are all neutral and sit on the ones-count combinatorics, so wherever rings exist
at all I expect them to recur.

## Addendum (2026-12-18, before the rerun; the first attempt was stopped at Tyler's request and its partial
results were never written)

To keep usage small (Tyler, 2026-12-18): seeds 0-1 only (comparison arms also restricted to seeds 0-1), and
the arms w = 4 and overlap cost 2 are dropped. Six `gen` arms remain (w = 1, 2, 5; any full core; no overlap
cost; no rim switch). **PLATEAU now needs >= 5 of 6 arms to hold** (same ~80% bar). Everything else unchanged.
