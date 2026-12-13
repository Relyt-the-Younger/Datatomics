# L2 pre-registration: a pulsing sun

Written before any L2 run. Coordinator's call (2026-12-13 00:36Z, under the directorial control Tyler gave it,
following L1): test whether hot-cold cycling, rather than a steady gradient, makes energy flow select
molecules. This is the cyclic-input idea (PCR-like cycling; the Datacology's cyclic telemetry).

## World

Same as L1: triangle world, rule `satcore`, L = 64, density 0.05, sink column x = 32 fixed at occupancy 0.02.
**Pulsed arms:** the sun column x = 0 is redrawn every tick at 0.3 for the first half of each period ("day")
and 0.02 for the second half ("night"). Periods 50,000 and 100,000 ticks. Start field 0.1.
**Closed control, matched on ENDING heat** (fixing L1's flaw): pilots (seed 99) measure the pulsed worlds'
mean field occupancy (ticks 100k-200k) and the end occupancy of closed worlds started at 0.02, 0.05, 0.08
(200k ticks); the control's start field is interpolated so that it ends at the pulsed mean. Reported:
whether the control's final mean lands within 0.02 of the target. **Steady arm:** L1's driven records.
6 seeds per arm, 400,000 ticks, census every 25,000 (so it samples both day and night phases), outcomes
pooled over the last 4. Census as L1 (geometry-blind WL kinds, coarse kinds, ring elements, bands).

## Outcomes

* **P1 (primary), per pulsed arm:** top-5 exact-kind recurrence across seeds >= 0.3 AND >= matched control + 0.1.
* **P1c:** the same with coarse kinds.
* **P2:** ring-element recurrence, pulsed vs control vs steady (reported).
* **Heat match:** control mean occupancy within 0.02 of the target; if not, the comparison is flagged.

## Prediction written before the run

P1 NO. P1c probably NO; a modest rise over the steady arm is possible, because cycling repeatedly melts
and re-forms the most fragile clusters near the sun, which could favour the toughest ring elements. No
selection mechanism beyond toughness exists yet (nothing copies), so I don't expect a periodic table to
appear from cycling alone.
