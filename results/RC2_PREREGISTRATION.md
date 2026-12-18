# RC2 pre-registration: cut the dead rules; does bedrock pairing plus a strong core do the job?

Written before any RC2 run. Tyler approved (2026-12-18 03:28Z, "Please do").

* **Cut:** new rule `lean` = satcore without the neutrality test and the overlap cost (RC1 found both dead):
  any full six-way vertex is a closed core, rim switch on, core weight 3.
* **Bedrock + core:** new rule `paircore`: U = sum over vertices of |q| (each bit pairs with at most one
  opposite bit), and every pair that forms at a full six-way point counts (1 + w) times. No edge-only rule,
  no rim switch, no shape-defined saturation. w = 3 and 6.
* Condition: density 0.05, start field 0.1, seeds 0-2, 400k ticks, census as T4/RC1. Reference: T4 satcore
  seeds 0-2 at the same condition.

## Outcomes

* **lean holds** if free-ring mass >= 75% of satcore's and >= 3 of the big four are in its top 4.
* **paircore restores** (per weight) if free-ring mass >= 50% of satcore's and >= 3 big four in its top 4.

Prediction: lean holds. paircore: unsure, leaning no, because without a rim switch nothing stops closed rings
from pairing outward through their rim bits, so sheets may come back, as in RC1's no-rim-switch arm.
