# L2 report: a pulsing sun

Pre-registration: results/L2_PREREGISTRATION.md (5d836c5). Records: L2.json. Code: datatomics/run_l2.py.

## Verdicts as pre-registered

* **P1, cycling gives recurring molecules: NO** for both periods. Top-5 exact-kind recurrence: pulsed 50k 0.00,
  pulsed 100k 0.01, matched control 0.02, steady sun (L1) 0.00.
* **P1c, coarse kinds: NO.** Pulsed 0.04 and 0.04, control 0.15, steady 0.06.
* **P2, ring table:** pulsing made ring recurrence *lower*: 0.31 and 0.36 against 0.55 (control) and 0.53 (steady).
* **Heat match: FAILED.** Pulsed worlds averaged occupancy 0.085-0.096 (target 0.090). Even started at 0.02,
  the lowest pilot value, the control warmed itself through binding to 0.110-0.127. The interpolation hit its
  floor; I should have piloted lower starts. The control is warmer than the pulsed worlds, as in L1, though
  by less (0.02-0.04 against 0.09).

The prediction written before the run (P1 NO, P1c probably NO) held. The hoped-for "modest rise" from
cycling did not appear; the effect went the other way.

## What cycling did (exploratory)

* Pulsed worlds were cooler on average than the steady-sun worlds (night halves let the sink win), and cool
  satcore worlds favour open chains: 81% of matter sat in branched chains, 13% in free rings, against
  52% / 31% in the control.
* Rings again collect near the sun: of 163 rings counted in the 50k arm, 88 sat in the band next to the
  sun and none next to the sink. The control spread its rings evenly.
* Fewer rings (14-53 per world against 36-82 in the control) means a noisier ring table, which is part
  of why ring recurrence fell.

## Reading

Neither a steady nor a pulsing sun makes molecules recur more than a closed world. Energy flow in this
world moves heat around and sorts matter by temperature, but nothing in the physics yet turns a hot-cold
cycle into a preference for particular structures: there is no copying, no templating, and no structure
that uses the flow. On the grid, the chemistry seems to have done what it can at equilibrium (T4's ring
table). The next step that could give flow something to select is template pairing between rings or
chains, which the agreed plan deliberately leaves for the networked-space successor.
