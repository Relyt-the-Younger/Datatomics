# TC1 pre-registration: template copying, existence test

Written before any TC1 run. Tyler approved moving the budget here (2026-12-18 05:02Z). Rule: `lean` triangle
world. **The template is DESIGNED** (hand-placed); everything else is emergent.

## Setup

L = 64, loose digitons at density 0.03 (random), start field 0.05 (cold). One template strip of 16 up + 16
down triangles on row 32, x = 24-39, with random exposed bits and every internal contact opposite (fully
bound). A 3-row band around it starts empty. 4 seeds. Cold phase 100k ticks, census every 5k. Then one cycle:
the whole field is redrawn hot (occupancy 0.3) for 5k ticks, then redrawn cold (0.05) for 20k ticks.

## Outcomes

* **T1, templating:** for every digiton sitting on a template face (the 16 sites below and 16 above), test
  whether both of its contacts with the template are opposite ("full complement"), and the same test against
  the template's bits shifted by 1-15 positions (scrambled-sequence reference, same occupant). Pooled over the
  second half of the cold phase, censuses with the template >= 90% intact. PASS if aligned rate minus scrambled
  rate >= 0.2 with >= 20 occupied observations.
* **T2, release:** before heating, find the longest copy strand on the bottom face (>= 3 consecutive full
  complements, linked by filled up-triangles between them). PASS if, after the 5k hot ticks, the same strand
  (same values, linked) exists anywhere other than its birth place, in at least one seed.

## Prediction

T1 PASS: binding to a face rewards complementary bits, so occupants should match their own template position
far better than shifted positions. T2 NO: a copy strand needs loose pieces to link up beside the template
(two-step assembly, unlikely at this density in 100k ticks), and in the lean rule the template-copy bonds and
the copy's internal bonds are equally strong, so heat breaks both at random rather than peeling the copy off.
