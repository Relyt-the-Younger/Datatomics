# R3b pre-registration: the reversible world against a thermal (Metropolis) yardstick

Status: fixed before the R3b comparison. Follows R3 (KILL as pre-registered; see results/r3/REPORT.md),
whose yardstick assumed independent face pairs, which fails once most faces are bonded. Recommended
to Tyler on a decision card 2026-12-12 ~18:25Z; run on the recommended option while the card is open.

## Question

Is the reversible world's bond census, at the temperature read from its own field, the same as the
canonical (Boltzmann) ensemble of the same lattice at that temperature? If so, temperature and the
Boltzmann distribution have emerged with no temperature anywhere in the rule.

## Yardstick

datatomics/rev_mc.py: same lattice, same Datatoms, same three moves (column swap, row swap, J/K
quarter-turn pair-swaps), same bond energies, same refusal of moves changing bond energy by more
than 12 quanta. Random block anywhere, random move, accept with min(1, exp(delta_e / T)). No field.

## Comparison

For each of the 21 R3 worlds: MC at that world's measured T (R3.json), from the same initial matter
(same matter density and seed), 12,000,000 steps; census (face_census + 5 shuffles, as R3) every
1,200,000 steps from 6,000,000 on (6 snapshots, pooled). Quantity: ln(r_c / r_none) for ionic and
covalent, compared with the R3 world's pooled value.

## Calibration (disclosed)

Three MC calibration runs (seed 99, T = 3.96, 1.77, 0.6, 12M steps) set the run length (census
stable after about 2M steps) and gave ionic/covalent values within about 0.1-0.2 of the R3 worlds
at similar T. Bands below were chosen to allow census noise (about +-0.15 between snapshots), not
fitted to these runs.

## Outcomes

* O1: for each bond type, mean absolute difference (reversible minus MC) across the 21 worlds <= 0.20.
* O2: for each bond type, least-squares slope of reversible on MC values in [0.85, 1.15].
* PASS if O1 and O2 hold for both bond types; KILL if both fail for either type; otherwise PARTIAL.
* Exploratory: signed mean difference by temperature band (is the reversible world systematically
  hotter or colder than its field says).

Outputs results/r3b (JSON + REPORT.md). Runner datatomics/run_r3b.py.
