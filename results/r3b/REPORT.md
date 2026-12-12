# R3b report: the reversible world matches a thermal yardstick

Pre-registration: results/R3b_PREREGISTRATION.md (69f9cb1). Records: R3b.json. Tyler chose this
re-test on the decision card (18:29Z), after the run had started on the recommended option.

## Verdict as pre-registered: PASS

At the temperature read from each world's own field, the bond census of all 21 reversible worlds
matches a standard Metropolis (Boltzmann) sampler of the same lattice, moves and energies.

| Bond | Mean abs. difference (band <= 0.20) | Slope, reversible on MC (band 0.85-1.15) | Signed mean |
| --- | --- | --- | --- |
| Ionic | 0.16 | 0.97 | -0.07 |
| Covalent | 0.17 | 0.94 | -0.08 |

So the R3 "kill" was the yardstick, not the physics: the departures from the simple 4/T and 2/T
lines are saturation, and the thermal sampler shows the same departures. Temperature and the
Boltzmann distribution emerge from a rule that contains no temperature.

## Exploratory

* Warm worlds (T >= 2.3, 9 worlds) agree to within 0.1 almost everywhere.
* The differences are not random in the cold half. At T 1.1 to 1.8 the reversible worlds are less
  bonded than the sampler (by 0.14 to 0.37); at T about 0.6 they are more bonded (by 0.24 to 0.38).
  The T 1.1 to 1.4 worlds started with almost no field and were still forming bonds and heating at
  600k ticks, so they had not reached equilibrium. The T 0.6 excess is unexplained. Candidates are
  local heating (released quanta stay near new bonds, so the global field reads a slightly wrong T)
  or the sampler itself not having equilibrated at low T. A long cold run from both directions would
  settle it.
