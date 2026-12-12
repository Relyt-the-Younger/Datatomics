# U2 pre-registration: light charges loose matter (fixed 2026-12-12, before any U2 run)

Why: U1 found no ignition because polarising tape bytes made the energy supply the same process as
the damage. U2 (datatomics/unified2.py, tests/test_unified2.py) keeps charge, charge binding, bit and
charge conservation, step costs and the activation loan from U1, and changes only where energy lives:
light turns each cell's cold loose bits hot (probability rate(x) per cold bit per epoch, symmetric
gradient); hot bits cool at 1% per epoch; every bit a write flips draws a loose bit, hot first, and
each hot bit drawn releases e_hot units of work. Tapes are touched only by programs and thermal
noise. Tape bytes no longer store energy.

Calibration before this file (not results): at rate 0.05 and e_hot 16 planted M1 replicators die.
At rate 0.05, e_hot 64 (and at 0.2, 16) they spread over the soup within 500 epochs (32%
replicators, high-order entropy ~4.6), after which whole-tape replicators vanish while the soup
stays highly ordered (HOE ~6) and very active. The soup is then dominated by families of tapes
sharing a short common prefix that run to the step cap and overwrite both halves: short
self-spreading fragments that the whole-tape assay does not count. One unseeded 6,000-epoch pilot
(rate 0.2, e_hot 16) showed nothing (HOE 0.13).

Design: fresh random soups, 128x128, radius 2, spatial, rate 0.05, e_hot 64, cool 0.01, act 128,
cap 4096, 30,000 epochs, seeds 0-15 per arm. Arm C: Q0 = 32 (charge-selective). Arm B: Q0 = 1000
(charge-blind). Null: execution off, seeds 0-3. Measurements every 500 epochs; network every 5,000.

Outcomes.
  P1 Ignition (as in M1/U1): any measurement with whole-tape replicators >= 10% and HOE > 2.
  P1b Activity ignition (new, because of the calibration): any measurement with HOE > 2,
      whatever the assay says. A run that passes P1b but not P1 is classed "fragment ignition".
  Unified physics "ignites unseeded" if any run in C or B passes P1 and no null passes P1b.
  P2 Counts C vs B for P1 and P1b, two-sided Fisher exact tests.
  P3 For runs passing P1b: the network at the first measurement after HOE > 2 and at the end
     (cluster species): self-copy share, number of big cores, largest core share. Descriptive.
